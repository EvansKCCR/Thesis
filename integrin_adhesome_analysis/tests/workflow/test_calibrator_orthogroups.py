"""Synthetic tests only: no BLAST executables or production datasets."""
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

SCRIPT = Path(__file__).resolve().parents[2] / 'maintenance/annotate_orthogroups_calibrators.py'
spec = importlib.util.spec_from_file_location('calibrator_ogs', SCRIPT)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def hit(q, s, bits=100, cov=100):
    return dict(qseqid=q, sseqid=s, bitscore=bits, evalue=1e-20, pident=70, qcov=cov, scov=cov)


class ReciprocalTests(unittest.TestCase):
    def setUp(self):
        self.args = m.parser().parse_args(['--groups-dir', 'g', '--calibrators', 'c', '--labels', 'l', '--out', 'o'])

    def test_unique_ties_nonreciprocal_and_quality(self):
        forward = [hit('C1', 'M1')]
        reverse = {'M1': [hit('M1', 'C1')]}
        self.assertEqual(m.classify('C1', forward, reverse, self.args), 'reciprocal_unique')
        self.assertEqual(m.classify('C1', forward + [hit('C1', 'M2')], reverse, self.args), 'ambiguous_forward')
        self.assertEqual(m.classify('C1', forward, {'M1': [hit('M1', 'C1'), hit('M1', 'C2')]}, self.args), 'ambiguous_reverse')
        self.assertEqual(m.classify('C1', forward, {'M1': [hit('M1', 'C2')]}, self.args), 'nonreciprocal')
        # A weaker full-length hit must never replace a higher-scoring partial hit.
        self.assertEqual(m.classify('C1', [hit('C1', 'M1', 120, 20), hit('C1', 'M2')], reverse, self.args), 'forward_below_threshold')
        self.assertEqual(m.classify('C1', [], reverse, self.args), 'no_hit')

    def test_negative_does_not_transfer_identity(self):
        labels = {'neg': {'control_role': 'negative', 'protein_name': 'unrelated'}}
        members = {'M1': {'original_id': 'Sp__m', 'orthogroup': 'OG1', 'species': 'Sp'}}
        row = m.pair_row('C1', 'neg', 'Sp', [hit('C1', 'M1')], {'M1': [hit('M1', 'C1')]}, labels, members, self.args)
        self.assertFalse(row['positive_identity_support'])
        self.assertTrue(row['negative_control_flag'])
        group = list(m.group_rows(members, [row]))[0]
        self.assertEqual(group['positive_protein_names'], '')
        self.assertEqual(group['annotation_status'], 'negative_control_support_only')

    def test_fasta_labels_and_group_safety(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            group = root / 'OG1'
            group.mkdir()
            f = group / 'input.faa'
            f.write_text('>Sp__p\nMAAA\n>Sp__p\nMAAA\n')
            members, _, _ = m.load_groups(root)
            self.assertEqual(len(members), 1)
            f.write_text('>Sp__p\nMAAA\n>Sp__p\nMCCC\n')
            with self.assertRaisesRegex(ValueError, 'Conflicting duplicate'):
                m.load_groups(root)
            f.write_text('>unknown\nMAAA\n')
            with self.assertRaisesRegex(ValueError, 'species-map'):
                m.load_groups(root)
        self.assertEqual(m.bind_labels({'candidate|P1|GENE': 'MAAA'}, [{'accession': 'P1', 'class': 'Positive control'}])['candidate|P1|GENE']['control_role'], 'positive')
        with self.assertRaises(ValueError):
            m.bind_labels({'P1': 'MAAA'}, [{'accession': 'P1', 'class': 'unlabelled'}])

    def test_coverage_uses_coordinate_spans(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'hits.tsv'
            p.write_text('q\ts\t75\t100\t100\t200\t1\t80\t21\t100\t1e-20\t120\n')
            h = m.parse_hits(p)['q'][0]
            self.assertEqual(h['qcov'], 80)
            self.assertEqual(h['scov'], 40)

    def test_homology_keeps_nonbest_tied_and_negative_matches(self):
        # C1 has a stronger hit in another OG; M2 must still get a homology row.
        args = self.args
        calibrators = {'C1': 'positive', 'C2': 'negative'}
        labels = {'positive': {'control_role': 'positive', 'protein_name': 'Alpha'},
                  'negative': {'control_role': 'negative', 'protein_name': 'Beta'}}
        members = {c: dict(original_id=c, species='Bench_Homo_sapiens', orthogroup=og, sequence='MAAA')
                   for c, og in [('M1', 'OG1'), ('M2', 'OG2'), ('M3', 'OG3')]}
        forward = {'C1': [hit('C1', 'M1', 120), hit('C1', 'M2', 100)]}
        reverse = {'M1': [hit('M1', 'C1')], 'M2': [hit('M2', 'C1'), hit('M2', 'C2')],
                   'M3': [hit('M3', 'C1', cov=10)]}
        rows = list(m.homology_rows(forward, reverse, calibrators, members,
                                   {'positive': 'MAAA', 'negative': 'MAAA'}, labels, args))
        row = next(r for r in rows if r['member_id'] == 'M2' and r['control_role'] == 'positive')
        self.assertTrue(row['strong_human_identity_support'])
        self.assertEqual(row['reciprocal_status'], 'not_forward_best')
        self.assertTrue(any(r['member_id'] == 'M2' and r['control_role'] == 'negative' for r in rows))
        groups = m.add_homology_summary([dict(orthogroup=x) for x in ('OG1', 'OG2', 'OG3')], members, rows)
        self.assertEqual(groups[1]['human_homology_status'], 'mixed_positive_negative_homology')
        self.assertEqual(groups[1]['human_positive_protein_names'], 'Alpha')
        self.assertEqual(groups[1]['human_negative_protein_names'], 'Beta')
        self.assertEqual(groups[2]['human_homology_status'], 'below_human_identity_coverage_or_evalue_threshold')
        self.assertEqual(groups[2]['human_positive_protein_names'], '')

    def test_mocked_end_to_end_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            groups = root / 'groups'
            for og, seq in [('OG1', 'MAAA'), ('OG2', 'MCCC')]:
                (groups / og).mkdir(parents=True)
                (groups / og / 'input.faa').write_text(f'>Sp__{og}\n{seq}\n')
            cal = root / 'cal.faa'
            cal.write_text('>candidate|P1|A\nMAAA\n>candidate|N1|B\nMCCC\n')
            labels = root / 'labels.tsv'
            labels.write_text('accession\tclass\tprotein_name\nP1\tPositive control\tAlpha\nN1\tHard negative\tBeta\n')
            # Output must not be inside the directory containing calibration inputs.
            controls = root / 'controls'
            controls.mkdir()
            cal = cal.rename(controls / cal.name)
            out = root / 'results'
            argv = ['--groups-dir', str(groups), '--calibrators', str(cal), '--labels', str(labels), '--out', str(out)]
            calls = []

            def fake_run(command, **kwargs):
                calls.append(command)
                dest = Path(command[command.index('-out') + 1])
                if command[0] == 'makeblastdb':
                    for ext in ('.pin', '.phr', '.psq'):
                        Path(str(dest) + ext).write_text('synthetic-db')
                else:
                    rev = dest.name.startswith('reverse')
                    text = ''
                    for i in (1, 2):
                        q, s = (f'M{i:07}', f'C{i:07}') if rev else (f'C{i:07}', f'M{i:07}')
                        text += f'{q}\t{s}\t100\t4\t4\t4\t1\t4\t1\t4\t1e-20\t100\n'
                    dest.write_text(text)

            with contextlib.redirect_stdout(io.StringIO()), patch.object(m.subprocess, 'run', side_effect=fake_run), patch.object(m.subprocess, 'check_output', return_value='synthetic BLAST'), patch.object(m.shutil, 'which', return_value='synthetic'):
                self.assertEqual(m.main(argv + ['--check-inputs']), 0)
                self.assertFalse(out.exists())
                self.assertEqual(m.main(argv), 0)
                self.assertEqual(len(calls), 4)
                rows = m.table(out / 'orthogroup_annotations.tsv')
                self.assertEqual(rows[0]['positive_protein_names'], 'Alpha')
                self.assertEqual(rows[1]['annotation_status'], 'negative_calibrator_homology')
                self.assertEqual(rows[1]['reciprocal_annotation_status'], 'negative_control_support_only')
                self.assertEqual(m.main(argv + ['--resume']), 0)
                self.assertEqual(len(calls), 4)
                report = root / 'reannotated'
                reused = list(argv)
                reused[reused.index('--out') + 1] = str(report)
                self.assertEqual(m.main(reused + ['--reuse-searches', str(out)]), 0)
                self.assertEqual(len(calls), 4, 'Report-only reuse must not execute BLAST or makeblastdb')
                self.assertTrue((report / 'member_calibrator_homology.tsv').is_file())
                self.assertFalse((report / 'members.faa').exists(), 'Do not duplicate sequence databases for reporting')
                # A corrupted search is rerun, not trusted because a checkpoint exists.
                (out / 'forward_001.tsv').write_text('corrupt')
                with contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(m.main(reused + ['--reuse-searches', str(out)]), 1)
                self.assertEqual(m.main(argv + ['--resume']), 0)
                self.assertEqual(len(calls), 5)
                self.assertEqual(json.loads((out / 'summary.json').read_text())['groups'], 2)
                with contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(m.main(argv + ['--resume', '--min-identity', '40']), 1)


if __name__ == '__main__':
    unittest.main()
