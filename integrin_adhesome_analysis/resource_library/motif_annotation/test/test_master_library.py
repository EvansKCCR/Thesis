
# Resolve source resources independently of the caller working directory.
import sys as _layout_sys
from pathlib import Path as _LayoutPath
_LAYOUT_BUNDLE_ROOT = next(p for p in _LayoutPath(__file__).resolve().parents
                          if (p/'config/layout_paths.json').is_file() and (p/'pipeline_paths.py').is_file())
if str(_LAYOUT_BUNDLE_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_LAYOUT_BUNDLE_ROOT))
from pipeline_paths import activate as _layout_activate, resource_path as _layout_resource
_layout_activate()


import csv,hashlib,json,tempfile,unittest
from pathlib import Path
from collections import defaultdict
import master_library as ml
import family_motifs as fm


def family_rows(directory):
    root=Path(directory)/'adhesion_motif_annotations_by_family'
    rows=[]
    with (root/'index.tsv').open(encoding='utf-8') as handle:
        entries=list(csv.DictReader(handle,delimiter='\t'))
    for entry in entries:
        with (root/entry['file']).open(encoding='utf-8') as handle:
            rows.extend(csv.DictReader(handle,delimiter='\t'))
    return rows


class MasterTests(unittest.TestCase):
    def test_supplied_site_context_support_is_preserved_in_annotation_tier(self):
        with tempfile.TemporaryDirectory() as td:
            snapshot=ml.load(_layout_resource(fm.HERE/'Motif_library/adhesion_core.json'))
            snapshot['rules']=[snapshot['rules'][0]]
            rule=snapshot['rules'][0]
            family={'fibronectin_like':[dict(id='p',sequence='MALDVAAA')]}
            evidence=[dict(family='fibronectin_like',sequence_id='p',motif_id=rule['rule_id'],start=3,end=6,
                status='supported',criterion='compatible extracellular context',source='verified context fixture')]
            ml.scan(snapshot,family,defaultdict(list),evidence,_layout_resource(Path(td)),fm.write_tsv)
            rows=family_rows(td)
            self.assertFalse((Path(td)/'adhesion_motif_annotations.tsv').exists())
            self.assertFalse((Path(td)/'motif_annotations.tsv').exists())
            self.assertEqual(rows[0]['candidate_tier'],'context_supported_candidate')

    def test_current_scopes_and_workbook_parity(self):
        root=_layout_resource(fm.HERE/'Motif_library')
        core=ml.load(_layout_resource(root/'adhesion_core.json'));full=ml.load(_layout_resource(root/'motif_master.json'),'master')
        excel=ml.load(_layout_resource(root/'adhesion_motif_library.xlsx'))
        self.assertEqual(len(core['rules']),53);self.assertEqual(len(full['rules']),347)
        self.assertEqual({r['rule_id']:r['regex_python'] for r in core['rules']},
                         {r['rule_id']:r['regex_python'] for r in excel['rules']})
        self.assertTrue({r['rule_id'] for r in core['rules']}<={r['rule_id'] for r in full['rules']})
        self.assertEqual(len({r['regex_python'] for r in full['rules']}),347)
        self.assertFalse(core['context_filters_implemented'])

    def test_checksums_and_empty_patterns_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            path=_layout_resource(Path(td)/'library.json')
            data=json.loads((_layout_resource(fm.HERE/'Motif_library/adhesion_core.json')).read_text())
            data['rules'][0]['regex_python']='CHANGED'
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,'checksum'):ml.load(path)
            data['rules'][0]['regex_python']='A*'
            data['rules'][0]['regex_sha256']=hashlib.sha256(b'A*').hexdigest()
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,'Empty-matching'):ml.load(path)

    def test_one_regex_scan_keeps_full_sequence_anchors_and_candidate_tier(self):
        with tempfile.TemporaryDirectory() as td:
            path=_layout_resource(Path(td)/'library.json')
            data=json.loads((_layout_resource(fm.HERE/'Motif_library/adhesion_core.json')).read_text())
            r=data['rules'][0];r.update(regex_python='P..P$',regex_sha256=hashlib.sha256(b'P..P$').hexdigest())
            data['rules']=[r];path.write_text(json.dumps(data));snapshot=ml.load(path)
            family={'fibronectin_like':[dict(id='x',sequence='PPPPAPPXPAPPPP')]}
            ml.scan(snapshot,family,defaultdict(list),[],_layout_resource(Path(td)),fm.write_tsv)
            rows=family_rows(td)
            self.assertEqual(len(rows),1);self.assertEqual(rows[0]['peptide'],'PPPP')
            family_dir=_layout_resource(Path(td)/'adhesion_motif_annotations_by_family')
            family_files=list(family_dir.glob('*.tsv'))
            self.assertEqual(len(family_files),2)
            exported_rows=family_rows(td)
            self.assertEqual(len(exported_rows),1)
            self.assertEqual(exported_rows[0]['sequence_id'],'x')
            self.assertEqual(rows[0]['end'],'14')
            self.assertEqual(rows[0]['candidate_tier'],'sequence_only_candidate')
            self.assertNotIn('confidence_score',rows[0])
