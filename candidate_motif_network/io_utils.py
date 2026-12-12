"""Streaming source adapters; no source files are modified."""
import csv
import gzip
import hashlib
import json
import math
import re
from pathlib import Path


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()


def table(path, rows, fields):
    with Path(path).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore'); w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,sort_keys=True) if isinstance(v,(dict,list)) else v for k,v in r.items()})


def fasta(path):
    ident=None; seq=[]
    path=Path(path)
    opener=gzip.open if path.suffix.lower()=='.gz' else open
    with opener(path,'rt',encoding='utf-8-sig') as f:
        for line in f:
            if line.startswith('>'):
                if ident: yield ident,''.join(seq).upper()
                ident=line[1:].split()[0];seq=[]
            elif line.strip(): seq.append(line.strip())
    if ident: yield ident,''.join(seq).upper()


def context(root, sequences):
    root=Path(root); result={i:{'domains':[],'topology':'','localization':'','signalp':None} for i in sequences}
    issues=[]; files=[]; seen_domains=set()
    def issue(i,source,reason): issues.append(dict(protein_id=i,source=str(source),issue=reason))
    for p in sorted(root.glob('*')):
        if p.suffix=='.3line':
            files.append(p)
            with p.open(encoding='utf-8-sig') as f:
                for line in f:
                    if not line.startswith('>'):continue
                    ident=line[1:].split()[0]; seq=next(f,'').strip(); top=next(f,'').strip()
                    if ident not in result:continue
                    if seq!=sequences[ident] or len(seq)!=len(top) or set(top)-set('IOMSB'):
                        issue(ident,p,'topology_sequence_or_alphabet_mismatch');continue
                    previous=result[ident]['topology']
                    if previous and previous!=top:
                        issue(ident,p,'conflicting_topology');result[ident]['topology_conflict']=True
                    else:result[ident]['topology']=top
        elif 'deeploc' in p.name.lower():
            files.append(p)
            with p.open(encoding='utf-8-sig',newline='') as f:
                for row in csv.DictReader(f):
                    i=row.get('Protein_ID')
                    if i in result:
                        val=row.get('Localizations','')
                        if result[i]['localization'] and result[i]['localization']!=val:
                            issue(i,p,'conflicting_localization');result[i]['localization_conflict']=True
                        result[i]['localization']=val
        elif 'signalp' in p.name.lower():
            files.append(p)
            with p.open(encoding='utf-8-sig') as f:
                for line in f:
                    c=line.rstrip('\n').split('\t')
                    if len(c)<5 or c[0] not in result:continue
                    m=re.search(r'(\d+)-(\d+)',c[4]); value={'prediction':c[1],'cleavage_after':int(m[1]) if m else None}
                    if value['cleavage_after'] is not None and not 1<=value['cleavage_after']<len(sequences[c[0]]):
                        issue(c[0],p,'signalp_cleavage_out_of_bounds');continue
                    if result[c[0]]['signalp'] and result[c[0]]['signalp']!=value:
                        issue(c[0],p,'conflicting_signalp');result[c[0]]['signalp_conflict']=True
                    result[c[0]]['signalp']=value
        elif 'cdd' in p.name.lower():
            files.append(p)
            with p.open(encoding='utf-8-sig') as f:
                for n,line in enumerate(f,1):
                    if not line.startswith('Q#'):continue
                    c=line.rstrip('\n').split('\t');m=re.search(r'>(\S+)',c[0])
                    if not m or m[1] not in result:continue
                    i=m[1]
                    if len(c)<10:issue(i,p,f'incomplete_domain_row_{n}');continue
                    try:
                        a,b=int(c[3]),int(c[4]); ev=float(c[5]); bitscore=float(c[6])
                        if not 1<=a<=b<=len(sequences[i]) or not math.isfinite(ev) or ev<0 or not math.isfinite(bitscore):raise ValueError()
                    except (ValueError,IndexError):issue(i,p,f'invalid_domain_coordinates_line_{n}');continue
                    key=(i,c[7],a,b,c[1])
                    if key in seen_domains:continue
                    seen_domains.add(key)
                    result[i]['domains'].append(dict(accession=c[7],name=c[8],start=a,end=b,
                        hit_type=c[1],evalue=ev,bitscore=bitscore,superfamily=c[10].strip() if len(c)>10 else '',
                        incomplete=c[9].strip(),source=str(p),source_line=n))
    for i,c in result.items():
        if c.get('topology_conflict'):c['topology']=''
        if c.get('signalp_conflict'):c['signalp']=None
        if c.get('localization_conflict'):c['localization']=''
        for k in ('topology','localization','signalp','domains'):
            if not c[k]:issue(i,k,'missing_or_no_reported_hits' if k=='domains' else 'missing')
        # The sequence-bearing topology export verifies exact identity for reused context.
        c['sequence_verified']=bool(c['topology'])
        for d in c['domains']:d['sequence_verified']=c['sequence_verified']
        for optional in ('disorder','coiled_coil','structural_alignment','regulatory_state'):
            issue(i,optional,'not_supplied')
    return result,issues,files
