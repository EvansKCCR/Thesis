
# Resolve source resources independently of the caller working directory.
import sys as _layout_sys
from pathlib import Path as _LayoutPath
_LAYOUT_BUNDLE_ROOT = next(p for p in _LayoutPath(__file__).resolve().parents
                          if (p/'config/layout_paths.json').is_file() and (p/'pipeline_paths.py').is_file())
if str(_LAYOUT_BUNDLE_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_LAYOUT_BUNDLE_ROOT))
from pipeline_paths import activate as _layout_activate, resource_path as _layout_resource
_layout_activate()


import json
import csv
import tempfile
import unittest
from pathlib import Path
from collections import defaultdict
from unittest.mock import patch
import family_motifs as fm


class MotifTests(unittest.TestCase):
    def test_unassigned_alternative_retained_without_pooled_discovery(self):
        with tempfile.TemporaryDirectory() as d:
            root=_layout_resource(Path(d));inputs=_layout_resource(root/'inputs');inputs.mkdir()
            for family in ('unassigned_domain_candidate','component_reference_candidate','fibronectin_like_candidate'):
                (inputs/(family+'.faa')).write_text('>one\nACDENPAY\n>two\nACDENPVY\n')
            regions=_layout_resource(root/'regions.tsv')
            regions.write_text('family\tsequence_id\tregion\tstart\tend\n'
                               'unassigned_domain_candidate\tone\tPF00041\t1\t8\n')
            out=_layout_resource(root/'out')
            with patch.object(fm,'discover',wraps=fm.discover) as discovery,patch.object(fm,'external',wraps=fm.external) as external:
                self.assertEqual(fm.main(['--input-dir',str(inputs),'--regions',str(regions),'--out',str(out),'--discover']),0)
            self.assertEqual(set(discovery.call_args.args[0]),{'fibronectin_like_candidate'})
            self.assertEqual(set(external.call_args.args[0]),{'fibronectin_like_candidate'})
            def rows(name):
                with (_layout_resource(out/(name+'.tsv'))).open() as handle:return list(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual(len(rows('sequence_qc')),6)
            domain=next(row for row in rows('domain_inspection') if row['family']=='unassigned_domain_candidate' and row['sequence_id']=='one')
            self.assertEqual(domain['state'],'not_configured_screening_hypothesis')
            self.assertIn('PF00041',domain['observed'])
            self.assertTrue(any(row['family']=='unassigned_domain_candidate' for row in rows('adhesion_motif_annotations_by_family/index')))
            self.assertEqual({row['family'] for row in rows('external_stages') if row['stage']=='family_discovery'},
                             {'unassigned_domain_candidate','component_reference_candidate'})

    def test_overlaps_and_ambiguity(self):
        self.assertEqual(list(fm.occurrences('P..P', 'PPPPP')), [(1, 4, 'PPPP'), (2, 5, 'PPPP')])
        self.assertEqual(list(fm.occurrences('NP.Y', 'NPXY')), [])

    def test_fasta_validation(self):
        with tempfile.TemporaryDirectory() as d:
            p = _layout_resource(Path(d)/'a.fa')
            p.write_text('>a description\nnpay*\n')
            self.assertEqual(fm.read_fasta(p)[0]['sequence'], 'NPAY')
            for content in ['>a\nAA\n>a\nAA\n', '>a\nAA*AA\n', '>a\n', 'AAA\n']:
                p.write_text(content)
                with self.assertRaises(ValueError):
                    fm.read_fasta(p)

    def test_context_coordinates(self):
        spec = dict(context='c_terminal_window', window=10, regions=['cytoplasmic_tail'])
        self.assertEqual(fm.context_state(spec, 90, 94, 100, []), 'outside_context')
        self.assertEqual(fm.context_state(spec, 91, 94, 100, []), 'tail_window_only')
        self.assertEqual(fm.context_state(spec, 91, 94, 100, [('cytoplasmic_tail', 95, 100)]), 'outside_context')
        self.assertEqual(fm.context_state(spec, 95, 99, 100, [('cytoplasmic_tail', 95, 100)]), 'context_supported')
        self.assertEqual(fm.context_state(dict(context='domain', regions=['PF1']), 1, 3, 100, []), 'context_unverified')

    def test_dedup_background_and_singleton(self):
        rec = lambda i,s: dict(id=i, sequence=s)
        fam = {'a': [rec('a', 'ACDEFG'), rec('b', 'ACDEFG')], 'b': [rec('a', 'ACDEFG'), rec('c', 'LMNPQR')]}
        self.assertEqual(len(fm.unique(fam['a'])), 1)
        lib = dict(families={'a': {'motifs':['m']}, 'b': {'motifs':[]}}, motifs={'m':dict(pattern='ACD', interpretation='',source='')})
        _, _, p = fm.inspect(fam, lib, defaultdict(list))
        self.assertEqual((p[0]['target_total'],p[0]['other_total'],p[0]['other_positive']), (1,1,0))
        words, _ = fm.discover(fam, 3, 4, .5, 5)
        self.assertFalse(any(r['family']=='a' for r in words))

    def test_discovery_coordinates(self):
        fam = {'a':[dict(id='1',sequence='ACDEFG'),dict(id='2',sequence='ACDEFA')],
               'b':[dict(id='3',sequence='LMNPQR')]}
        words, sites = fm.discover(fam, 4, 5, 1, 10)
        self.assertTrue(any(r['motif']=='ACDEF' for r in words))
        for row in sites:
            seq = next(r['sequence'] for r in fam[row['family']] if r['id']==row['sequence_id'])
            self.assertEqual(seq[row['start']-1:row['end']], row['motif'])

    def test_region_validation_and_pwm_alphabet(self):
        with tempfile.TemporaryDirectory() as d:
            p=_layout_resource(Path(d)/'r.tsv')
            p.write_text('family\tsequence_id\tregion\tstart\tend\na\tx\tPF1\t0\t4\n')
            with self.assertRaises(ValueError):
                fm.load_regions(p, {'a':[dict(id='x',sequence='ACDE')]})
            p.write_text('MEME version 5\nALPHABET= ACGT\nMOTIF x\n')
            with self.assertRaises(ValueError):
                fm.check_meme(p)

    def test_end_to_end_and_missing_tools(self):
        with tempfile.TemporaryDirectory() as d:
            root=_layout_resource(Path(d)); inputs=_layout_resource(root/'inputs'); inputs.mkdir()
            (_layout_resource(inputs/'integrin_beta.fasta')).write_text('>one\nACDENPAY\n>two\nACDENPVY\n')
            out=_layout_resource(root/'out')
            with patch('family_motifs.shutil.which', return_value=None):
                self.assertEqual(fm.main(['--input-dir',str(inputs),'--out',str(out),'--external','run','--min-streme','2']),0)
            manifest=json.loads((_layout_resource(out/'manifest.json')).read_text())
            self.assertTrue(manifest['completed'])
            self.assertIn('executable unavailable',(_layout_resource(out/'external_stages.tsv')).read_text())
            self.assertTrue(any('MOTIF_' in p.read_text() for p in (out/'adhesion_motif_annotations_by_family').glob('*.tsv') if p.name!='index.tsv'))
            with self.assertRaises(SystemExit):
                fm.main(['--input-dir',str(inputs),'--out',str(out)])

    def test_domain_counts_deduplicate_intervals(self):
        fam={'a':[dict(id='x',sequence='ACDEFG')]}
        lib={'families':{'a':{'domain_alternatives':[{'PF1':2}]}}}
        regions=defaultdict(list, {('a','x'):[('PF1',1,2),('PF1',1,2)]})
        self.assertEqual(fm.inspect_domains(fam,lib,regions)[0]['state'],'domain_count_rule_not_met')
        regions['a','x'].append(('PF1',4,6))
        self.assertEqual(fm.inspect_domains(fam,lib,regions)[0]['state'],'domain_count_rule_supported')

    def test_external_failure_blocks_dependents(self):
        import argparse
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            args=argparse.Namespace(external='run',timeout=5,min_width=6,max_width=15,
                top=2,seed=1729,min_streme=2,qvalue=.05,known_meme=None)
            fam={'a':[dict(id='1',sequence='ACDEFG'),dict(id='2',sequence='LMNPQR')]}
            with patch('family_motifs.shutil.which', side_effect=lambda x:x), patch(
                    'family_motifs.subprocess.run', return_value=subprocess.CompletedProcess([],1,'','bad')):
                stages,_,_=fm.external(fam,_layout_resource(Path(d)),args)
            self.assertEqual(stages[0]['status'],'failed')
            self.assertEqual(stages[1]['status'],'skipped')
            commands=json.loads((_layout_resource(Path(d)/'commands.json')).read_text())
            self.assertIn('--protein',commands[0]['argv'])
            self.assertNotIn('--dna',commands[0]['argv'])


if __name__ == '__main__':
    unittest.main()
