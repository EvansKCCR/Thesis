"""Join stage 2 evidence onto the preserved stage 1 species/protein hypotheses."""

# Resolve source resources independently of the caller working directory.
import sys as _layout_sys
from pathlib import Path as _LayoutPath
_LAYOUT_BUNDLE_ROOT = next(p for p in _LayoutPath(__file__).resolve().parents
                          if (p/'config/layout_paths.json').is_file() and (p/'pipeline_paths.py').is_file())
if str(_LAYOUT_BUNDLE_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_LAYOUT_BUNDLE_ROOT))
from pipeline_paths import activate as _layout_activate, resource_path as _layout_resource
_layout_activate()


import csv
import hashlib
from collections import defaultdict
import json
from pathlib import Path
import re
from typing import NamedTuple
from site_context import POLICY_VERSION as MOTIF_CONTEXT_VERSION


class MotifSite(NamedTuple):
    start: str
    end: str
    motif_id: str
    peptide: str
    tier: str
    scored: bool
    evolutionary: bool
    evidence: str


def iter_tsv(path):
    path = _layout_resource(path)
    if path.is_file():
        with path.open(encoding='utf-8-sig', newline='') as handle:
            yield from csv.DictReader(handle, delimiter='\t')


def read(path):
    return list(iter_tsv(path))


def iter_motif_annotations(motifs):
    """Stream indexed family tables; read legacy combined inputs only if no index exists."""
    directory=motifs/'adhesion_motif_annotations_by_family'
    index=directory/'index.tsv'
    if index.is_file():
        seen=set()
        for entry in read(index):
            name=entry.get('file','')
            if not name or Path(name).name!=name or name in seen or name=='index.tsv':
                raise ValueError('Invalid or duplicate motif family filename: '+name)
            seen.add(name)
            path=directory/name
            if not path.is_file():raise ValueError('Missing motif family file: '+str(path))
            count=0
            with path.open(encoding='utf-8-sig',newline='') as handle:
                for row in csv.DictReader(handle,delimiter='\t'):
                    if row.get('family')!=entry['family']:
                        raise ValueError('Motif family/index mismatch: '+name)
                    count+=1
                    yield row
            if count!=int(entry['annotation_rows']):raise ValueError('Motif family row-count mismatch: '+name)
        return
    for name in ('motif_annotations.tsv','adhesion_motif_annotations.tsv'):
        path=motifs/name
        if path.is_file():
            with path.open(encoding='utf-8-sig',newline='') as handle:
                yield from csv.DictReader(handle,delimiter='\t')
            return


def integer(value):
    return max([int(n) for n in re.findall(r'\d+',str(value or ''))],default=0)


def join(annotation,handoff,panel,orthology,rows,benchmark):
    """No reference accession, HOG or exact sequence can replace a family hypothesis."""
    motifs=_layout_resource(annotation/'motifs')
    if panel is not None:
        targets=json.loads((_layout_resource(panel/'targets.json')).read_text())
        panel_manifest=_layout_resource(panel/'workflow_manifest.json')
        panel_sha256=hashlib.sha256(_layout_resource(panel_manifest).read_bytes()).hexdigest() if _layout_resource(panel_manifest).exists() else ''
        species=json.loads((_layout_resource(panel/'species.json')).read_text());references=[s for s in species if s not in targets]
    else:
        manifest=_layout_resource(handoff/'workflow_manifest.json')
        panel_manifest_data=json.loads(_layout_resource(manifest).read_text(encoding='utf-8')) if _layout_resource(manifest).is_file() else {}
        targets=panel_manifest_data.get('target_species') or sorted({r.get('Specie','') for r in rows if r.get('Specie')})
        species=list(targets);references=[];panel_sha256=''
    report=read(_layout_resource(orthology/'candidates/candidate_report.tsv')) if orthology is not None else []
    reports={r['candidate_id']:r for r in report}
    hogs=read(_layout_resource(orthology/'candidates/candidate_HOGs.tsv')) if orthology is not None else []
    contexts=read(motifs/'sequence_context.tsv');cdds=read(motifs/'CDD_specific_hits.tsv')
    source=read(_layout_resource(annotation/'external_evidence.tsv'));external={r['protein_id']:r for r in source}
    context={r['sequence_id']:r for r in contexts}
    regions=defaultdict(set)
    for item in iter_tsv(motifs/'used_regions.tsv'):
        if item['region'] in ('transmembrane', 'signal_peptide'):
            regions[item['sequence_id']].add((item['region'],item['start'],item['end']))
    cdd_by_id=defaultdict(dict)
    for item in cdds:
        cdd_by_id[item['sequence_id']][(item['accession'],item['start'],item['end'])]=item
    def motif_key(row):
        return row['protein_id'], (row.get('motif_family') or row.get('family') or '').strip().casefold()

    relevant = {motif_key(row) for row in rows}
    sites=defaultdict(dict);ignored=defaultdict(int)
    priority={'context_supported_candidate':2,'context_compatible_candidate':1}
    for item in iter_motif_annotations(motifs):
        pid=item['sequence_id']
        tier=item.get('candidate_tier')
        if (item.get('context_policy_version')!=MOTIF_CONTEXT_VERSION
                or item.get('context_filter_status')!='context_compatible' or tier not in priority
                or item.get('scan_scope')!='adhesion_associated'):
            ignored[pid]+=1
            continue
        family_key = pid, item['family'].strip().casefold()
        if family_key not in relevant:
            continue
        bucket=sites[family_key]
        key=item.get('site_group_id') or (item['motif_id'],item['start'],item['end'],item['peptide'])
        if key not in bucket or priority[tier]>priority[bucket[key].tier]:
            is_scored_site = item.get('annotation_origin') == 'canonical' or any(
                kind.startswith('CONTEXT_SLIM') for kind in item.get('feature_types','').split(';'))
            bucket[key] = MotifSite(item['start'], item['end'], item['motif_id'], item.get('peptide',''),
                           tier, is_scored_site, bool(item.get('variant_ids')), item.get('site_evidence',''))
    joined=[];topology=[]
    for original in rows:
        row=dict(original);pid=row['protein_id'];rep=reports.get(pid,{})
        row.update(benchmark)
        row['orthology_panel_sha256']=panel_sha256
        row['domain_order_check']=row.get('order_check',row.get('domain_order_check',''))
        row['Orthology_mapping_status']=rep.get('mapping_status','not_run' if orthology is None else 'not_in_candidate_report')
        row['Orthology_Orthogroup']=rep.get('Orthogroup','');row['Orthology_HOG']=rep.get('HOG','')
        row['Orthology_HOG_status']=rep.get('HOG_status','not_run' if orthology is None else 'not_in_candidate_report')
        row['Orthology_analysis_completed']=bool(rep)
        row['Orthology_target_species']=';'.join(targets)
        reference_present=[];direct=[]
        linked={h.strip() for h in row['Orthology_HOG'].split(';') if h.strip()}
        source_hogs=[r for r in hogs if r.get('HOG',r.get('Orthogroup','')) in linked]
        for sp in species:
            copies=integer(rep.get(sp+'_HOG_copy_counts'))
            members=sorted({g.strip() for h in source_hogs for g in h.get(sp,'').split(',') if g.strip()})
            if not copies:copies=len(members)
            row['Orthology_'+sp+'_HOG_copy_count']=copies
            if sp in references:
                row['Orthology_'+sp+'_direct_orthologues']=rep.get(sp+'_orthologues','')
                row['Orthology_'+sp+'_relationship']=rep.get(sp+'_relationship','')
                row['Orthology_'+sp+'_HOG_members']='; '.join(members)
                if copies or members or rep.get(sp+'_orthologues'):reference_present.append(sp)
                if rep.get(sp+'_orthologues'):direct.append(sp)
        row['Orthology_HOG_reference_species_count']=len(reference_present)
        row['Orthology_direct_reference_count']=len(direct)
        row['Orthology_reference_support']='; '.join(reference_present)
        row['Orthology_interpretation']=('Reference-species representation in the sampled HOG panel; benchmark weight applies to orthology score only'
            if orthology is not None else 'Orthology not run; this preliminary audit uses available non-orthology evidence')
        ss=sorted(sites.get(motif_key(row), {}).values(),key=lambda site:(int(site.start),int(site.end),site.motif_id))
        motif_sites=[site for site in ss if site.scored]
        tiers={site.tier for site in motif_sites}
        row.update(MotifPrediction_bearer_family=row.get('family') or row.get('motif_family') or '',
            MotifPrediction_context_policy_version=MOTIF_CONTEXT_VERSION,
            MotifPrediction_raw_match_count=len(ss),MotifPrediction_distinct_site_count=len({(site.start,site.end,site.peptide) for site in ss}),
            MotifPrediction_library_ids='; '.join(sorted({site.motif_id for site in ss})),MotifPrediction_candidate_tiers=';'.join(sorted(tiers)),
            MotifPrediction_context_supported_count=sum(site.tier=='context_supported_candidate' for site in motif_sites),
            MotifPrediction_context_compatible_count=sum(site.tier=='context_compatible_candidate' for site in motif_sites),
            MotifPrediction_context_conflict_count=0,MotifPrediction_sequence_only_count=0,
            MotifPrediction_priority_site_count=len(motif_sites),MotifPrediction_review_only_count=0,
            MotifPrediction_evolutionary_site_count=sum(site.evolutionary for site in ss),
            MotifPrediction_evolutionary_region_count=len(ss)-len(motif_sites),
            MotifPrediction_ignored_superseded_count=ignored[pid],
            MotifPrediction_priority_sites='; '.join(f'{site.motif_id}:{site.start}-{site.end}' for site in motif_sites[:20]),
            MotifPrediction_context_summary='; '.join(sorted({site.evidence for site in ss}-{''})))
        ctx=context.get(pid,{});ext=external.get(pid,{})
        row['DeepLoc_2.1']=ext.get('DeepLoc_2_1') or ctx.get('deeploc_localizations','')
        row['SignalP.v6.0']=ext.get('SignalP_v6_0') or ctx.get('signalp_prediction','')
        row['DeepTMHMM']=ext.get('DeepTMHMM') or '; '.join(('TM' if name=='transmembrane' else 'SP')+' '+a+'-'+b for name,a,b in sorted(regions[pid]) if name in ('transmembrane','signal_peptide'))
        cd=sorted(cdd_by_id[pid].values(),key=lambda hit:(int(hit['start']),int(hit['end']),hit['short_name']))
        row['NCBI_CDD_hits']=json.dumps(cd,sort_keys=True)
        row['NCBI_CDD_architecture']=';'.join(dict.fromkeys(text for text in
            [ext.get('NCBI_CDD_architecture',''),*(f"{r['short_name']}:{r['start']}-{r['end']}" for r in cd)] if text))
        row['NCBI_CDD_source']=ext.get('source','') or ('verified stage 2 CDD selected hits' if cd else '')
        row['NCBI_CDD_selected_hit_count']=len(cd)
        row['NCBI_CDD_best_evalue']=min((float(r['evalue']) for r in cd),default=None)
        row['External_evidence_source']=ext.get('source','')
        joined.append(row)
        topology.append(dict(protein_id=pid,DeepLoc_Localizations=row['DeepLoc_2.1'],DeepLoc_Cytoplasm=ctx.get('deeploc_cytoplasm',''),
            DeepLoc_Extracellular=ctx.get('deeploc_extracellular',''),DeepTMHMM_summary=row['DeepTMHMM'],SignalP_prediction=row['SignalP.v6.0']))
    topology=list({r['protein_id']:r for r in topology}.values())
    direct_orthologues=(read(_layout_resource(orthology/'candidates/direct_orthologues.tsv'))
                        if orthology is not None else [])
    motif_index=motifs/'adhesion_motif_annotations_by_family/index.tsv'
    all_cdd = _layout_resource(motifs/'CDD_hits.tsv')
    evidence_files = {}
    if all_cdd.is_file():
        evidence_files['NCBI_CDD_all_hits'] = dict(path=str(all_cdd.resolve()), size_bytes=all_cdd.stat().st_size)
    support=dict(reference_species=references,target_species=targets,benchmark=benchmark,
        evidence_files=evidence_files,
        motif_annotation_index=str(motif_index.resolve()) if motif_index.is_file() else '',tables=dict(
        Orthology_candidate_report=report,Orthology_HOGs=hogs,
        Direct_orthologues=direct_orthologues,NCBI_CDD_selected_hits=cdds,Topology_predictions=topology))
    return joined,support
