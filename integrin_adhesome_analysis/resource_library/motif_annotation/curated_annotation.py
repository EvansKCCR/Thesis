"""Current full-sequence motif matching and sequence-verified topology import."""

# Resolve source resources independently of the caller working directory.
import sys as _layout_sys
from pathlib import Path as _LayoutPath
_LAYOUT_BUNDLE_ROOT = next(p for p in _LayoutPath(__file__).resolve().parents
                          if (p/'config/layout_paths.json').is_file() and (p/'pipeline_paths.py').is_file())
if str(_LAYOUT_BUNDLE_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_LAYOUT_BUNDLE_ROOT))
from pipeline_paths import activate as _layout_activate, resource_path as _layout_resource
_layout_activate()

import re
import zipfile
from pathlib import Path
AA=set("ACDEFGHIKLMNPQRSTVWY")


def occurrences(regex,seq):
    # Search the full sequence, advancing one residue past each match start.
    # This preserves overlapping hits and full-sequence anchors.
    pos = 0
    while pos < len(seq):
        hit = regex.search(seq, pos)
        if hit is None:
            break
        pos = hit.start() + 1
        peptide = hit.group()
        if peptide and set(peptide) <= AA:
            yield pos, hit.end(), peptide


def import_topology(paths,families,regions):
    seqs={(f,r['id']):r['sequence'] for f,rs in families.items() for r in rs}
    predictions={}
    for path in paths:
        if _layout_resource(Path(path)).suffix.lower()=='.zip':
            with zipfile.ZipFile(path) as archive:
                members=[n for n in archive.namelist() if n.endswith('predicted_topologies.3line')]
                if not members: raise ValueError(f'No topology records in {path}')
                sources=[(str(_layout_resource(Path(path)).resolve())+'!'+n,archive.read(n).decode('utf-8')) for n in members]
        else:
            sources=[(str(_layout_resource(Path(path)).resolve()),_layout_resource(Path(path)).read_text())]
        for source,text in sources:
            lines=[l.strip() for l in text.splitlines() if l.strip()]
            if len(lines)%3: raise ValueError(f'Invalid 3line topology file: {source}')
            for i in range(0,len(lines),3):
                header,seq,top=lines[i:i+3]
                if not header.startswith('>') or len(seq)!=len(top) or set(top)-set('IOMSBX'):
                    raise ValueError(f'Invalid topology record in {source}')
                key=header[1:].split()[0]
                value=(seq,top)
                if key in predictions and predictions[key][:2]!=value: raise ValueError('Conflicting topology: '+key)
                predictions[key]=(seq,top,source)
    audit=[]
    for (family,ident),seq in seqs.items():
        pred=predictions.get(ident)
        state='missing' if pred is None else 'sequence_mismatch' if pred[0]!=seq else 'exact_sequence_verified'
        audit.append(dict(family=family,sequence_id=ident,status=state,source=pred[2] if pred else ''))
        if state!='exact_sequence_verified': continue
        top=pred[1]
        for m in re.finditer(r'(I+|O+|M+|S+|B+|X+)',top):
            label={'I':'predicted_inside','O':'predicted_outside','M':'transmembrane','B':'transmembrane','S':'signal_peptide','X':'unknown_topology'}[m.group()[0]]
            regions[family,ident].append((label,m.start()+1,m.end()))
        # Tail only for a single membrane-spanning helix followed by terminal inside residues.
        tm=list(re.finditer('M+',top))
        tail=re.search('I+$',top)
        if len(tm)==1 and tail and tm[0].end()==tail.start():
            regions[family,ident].append(('cytoplasmic_tail',tail.start()+1,len(seq)))
    return audit
