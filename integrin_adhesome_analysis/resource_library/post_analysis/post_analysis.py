"""Sequential post-audit molecular reconstruction and deterministic evidence weighting."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace

# The main workflow and the source evaluator share this package, with no external run layout assumptions.
HERE=Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0,str(HERE))
from pipeline_paths import ROOT, CONFIG, DETECTION, default_thread_count
from build_adhesome_reference import apply_classification, check_candidates, digest as object_digest, read_sheet
from family_requirement_sources import digest, fasta, keyed, read_rows, pfam_catalog
from network_reconstruction import reconstruct, evaluation_inputs, write_rows, reviewed_prior
from evaluate_family_requirements import evaluate
from family_reconciliation import candidate_report, audit_candidate_report, reconcile_orthogroups, select_species, load_portable_aliases, annotate_cohort, annotate_workflow_modules, orthogroup_ids

REGISTRY=CONFIG/'post_analysis/reference_registry.json'
REVIEWED='reviewed_candidate_library.tsv'
CLASSIFIED='classified_candidate_library.tsv'
NODE='node_library.csv'
EDGE='proposed_edge_library.csv'
WEIGHTED=('weighted_node_library.csv','weighted_edge_library.csv','requirement_assessment_ledger.jsonl','assessment_metadata.json')


def add_command(subparsers):
    p=subparsers.add_parser('post-analysis',help='Review saved audits, reconstruct mechanistic networks and weight computational evidence')
    source=p.add_mutually_exclusive_group(required=True)
    source.add_argument('--reviewed',type=Path,help='Reviewed candidate workbook or TSV/CSV; preserves curated decisions')
    source.add_argument('--audit',type=Path,help='Saved Stage 2 audit file or directory; runs existing post-hoc and architecture review if not supplied')
    p.add_argument('--sheet',default='Audited_family_assignment')
    p.add_argument('--refinement',type=Path,help='Existing Stage_2_posthoc_refinement.tsv or its directory')
    p.add_argument('--architecture',type=Path,help='Existing final_architecture_annotations.tsv or its directory')
    p.add_argument('--species',action='append',help='Restrict output to this audit species; repeat for multiple species (default: all)')
    p.add_argument('--orthology',type=Path,help='Current candidate_report.tsv or orthology directory; verifies and completes current OG membership')
    p.add_argument('--compartment-family-inventory',type=Path,help='Optional reviewed architecture inventory for this exact orthology run')
    p.add_argument('--registry',type=Path,default=REGISTRY,help='Reviewed consolidated reference and mechanism registry')
    p.add_argument('--fasta',type=Path,required=True,help='Current candidate FASTA with exact protein identifiers')
    p.add_argument('--evidence-dir',type=Path,help='Completed candidate motif evidence directory; detects domain/catalytic/evolutionary files and candidate FASTA')
    p.add_argument('--evidence-fasta',type=Path,help='Original sequence FASTA used to generate the returned CDD/evolutionary evidence')
    p.add_argument('--cdd',type=Path,help='Saved domain_evidence.tsv or main motif-stage CDD_hits.tsv')
    p.add_argument('--catalytic',type=Path,help='Saved domain_catalytic_assessment.tsv')
    p.add_argument('--evolutionary',type=Path,help='Saved evolutionary_observations.json')
    p.add_argument('--topology',type=Path,help='Sequence-bearing DeepTMHMM .3line file')
    p.add_argument('--motifs',type=Path,help='Existing adhesion_motif_annotations_by_family directory with index.tsv')
    p.add_argument('--prior-network',type=Path,help='Optional exact historical node, proposed-edge and edge-feature tables for evidence reuse')
    p.add_argument('--pfam-catalog',type=Path,default=DETECTION/'databases/pfam/source_v1.0')
    p.add_argument('--overrides',type=Path,help='Reviewed requirement rule-expression overrides')
    p.add_argument('--alignment-anchors',type=Path,help='Reviewed TSV of sequence-verified alignment anchors')
    p.add_argument('--pair-evidence',type=Path,help='Reviewed exact-endpoint evidence TSV')
    p.add_argument('--assessment-cache',type=Path,help='Optional existing assessment cache for sequential runs; entries are checked against their evidence and rule contracts')
    p.add_argument('--threads',type=int,default=default_thread_count())
    p.add_argument('--max-proposed-edges',type=int,help='Optional resource budget; stop before exceeding this many unique graph edges')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--resume',action='store_true',help='Reuse verified stages and reassess changed input contracts')
    p.add_argument('--stop-after',choices=('review','network','weighting'),default='weighting')
    p.set_defaults(func=run)


def read_candidates(path,sheet):
    if path.suffix.lower()=='.xlsx':
        from openpyxl import load_workbook
        workbook=load_workbook(path,read_only=True,data_only=True)
        try:
            return read_sheet(workbook,sheet)
        finally:
            workbook.close()
    return list(read_rows(path,'\t' if path.suffix.lower()=='.tsv' else ','))


def write_tsv(path,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,delimiter='\t',fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)


def normalize(rows,registry):
    aliases=registry.get('species_aliases',{})
    for row in rows:
        row['Specie']=aliases.get(row.get('Specie',''),row.get('Specie',''))
        row['putative_audited_family']=row.get('putative_audited_family') or 'unassigned'
        for field in ('Orthology_Orthogroup','Pfam_architecture','NCBI_CDD_architecture','Consolidated_architecture'):
            row.setdefault(field,'')
        if not row.get('Consolidated_architecture'):
            row['Consolidated_architecture']=row.get('consolidated_architecture') or ';'.join(filter(None,(row['Pfam_architecture'],row['NCBI_CDD_architecture'])))
        try:
            length=float(row.get('length',''))
            if length<1 or not length.is_integer(): raise ValueError()
        except ValueError as exc:
            raise ValueError('Invalid protein length: '+str(row.get('protein_id',''))) from exc
    check_candidates(rows)
    keyed(rows,'protein_id')  # All cross-stage sequence evidence uses the workflow's globally unique IDs.
    return rows


def overlay_review(rows,review_path,registry,architecture=False,manual=False):
    records=read_candidates(review_path,'Audited_family_assignment')
    aliases=registry.get('species_aliases',{})
    evidence=keyed((dict(r,Specie=aliases.get(r['Specie'],r['Specie'])) for r in records),'Specie','protein_id')
    source_keys={(r['Specie'],r['protein_id']) for r in rows}
    if set(evidence)!=source_keys:
        raise ValueError(f'Review cohort mismatch for {review_path}: missing {len(source_keys-set(evidence))}, extra {len(set(evidence)-source_keys)}')
    for row in rows:
        reviewed=evidence[row['Specie'],row['protein_id']]
        if architecture:
            def group(value):
                groups=orthogroup_ids(value)
                return next(iter(groups)) if len(groups)==1 else ''
            if group(reviewed.get('Orthology_Orthogroup','')) != group(row['Orthology_Orthogroup']) or float(reviewed['length'])!=float(row['length']):
                raise ValueError('Architecture review identity mismatch: '+row['protein_id'])
            row.update({key:value for key,value in reviewed.items() if key.startswith(('architecture_','final_')) or key=='consolidated_architecture'})
            if not manual:
                row['original_audited_family']=row['putative_audited_family']
                row['original_protein_name']=row.get('protein_name','')
                row['putative_audited_family']=reviewed.get('final_audited_family') or 'unassigned'
                row['protein_name']=reviewed.get('final_protein_name') or row.get('protein_name','')
                row['Consolidated_architecture']=reviewed.get('consolidated_architecture') or row['Consolidated_architecture']
        else:
            row.update({key:value for key,value in reviewed.items() if key.startswith('posthoc_')})


def path_or_child(path,child):
    return (path/child if path.is_dir() else path) if path else None


def checked(path):
    if path and not path.is_file():
        raise FileNotFoundError(path)
    return path


def review_stage(args,source,registry,scratch):
    rows=normalize(read_candidates(source,args.sheet),registry)
    report_path, report = audit_candidate_report(source,getattr(args,'orthology',None))
    # The architecture review must use the same current orthogroup assignments.
    # Preserve the audit evidence when the workbook already has membership.
    reconcile_orthogroups(rows,report)
    refined=path_or_child(args.refinement,'Stage_2_posthoc_refinement.tsv')
    architecture=path_or_child(args.architecture,'final_architecture_annotations.tsv')
    if args.audit:
        entry=ROOT/'main/adhesome_workflow.py'
        if refined is None and not any('posthoc_status' in row for row in rows):
            target=scratch/'refinement'
            run_review([sys.executable,'-B',str(entry),'refine-unresolved','--input',str(source),'--sheet',args.sheet,'--out',str(target)])
            refined=target/'Stage_2_posthoc_refinement.tsv'
        if architecture is None:
            target=scratch/'architecture'
            command=[sys.executable,'-B',str(entry),'architecture-audit','--input',str(source),'--sheet',args.sheet,'--out',str(target),'--protein-fasta',str(args.fasta)]
            if getattr(args,'orthology',None) and report_path:
                command+=['--orthology',str(report_path)]
            if getattr(args,'compartment_family_inventory',None):
                command+=['--compartment-family-inventory',str(args.compartment_family_inventory)]
            run_review(command)
            architecture=target/'final_architecture_annotations.tsv'
    if refined:
        overlay_review(rows,checked(refined),registry)
    if architecture:
        overlay_review(rows,checked(architecture),registry,architecture=True,manual=bool(args.reviewed))
        details=architecture.with_name('architecture_audit_evidence.tsv')
        if details.is_file():
            aliases=registry.get('species_aliases',{})
            lookup=keyed((dict(r,Specie=aliases.get(r['Specie'],r['Specie'])) for r in read_rows(details,'\t')),'Specie','protein_id')
            if lookup.keys()!={(r['Specie'],r['protein_id']) for r in rows}:
                raise ValueError('Detailed architecture evidence cohort differs from the reviewed candidates')
            for row in rows:
                values=lookup[row['Specie'],row['protein_id']]
                row.update({k:v for k,v in values.items() if k.startswith(('architecture_','final_','inventory_','variant_')) and k not in row})
    rows=select_species(rows,getattr(args,'species',None),registry.get('species_aliases',{}))
    write_tsv(scratch/REVIEWED,rows)
    return dict(candidates=len(rows),family_counts=dict(Counter(r['putative_audited_family'] for r in rows)),
                review_mode='curated input' if args.reviewed else 'post-hoc and domain-architecture review')


def run_review(command):
    if subprocess.run(command).returncode:
        raise ValueError(f'{command[3]} failed; inspect the preceding review error and resume after correcting it')


def file_hash(path, cache=None):
    path=path.resolve()
    key=str(path)
    stat=path.stat()
    stamp=(stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)
    if cache is not None and key in cache and cache[key][0]==stamp:
        return cache[key][1]
    checksum=digest(path)
    current=path.stat()
    if (current.st_size,current.st_mtime_ns,current.st_ctime_ns)!=stamp:
        raise ValueError('Input changed during checksum calculation: '+key)
    if cache is not None:
        cache[key]=(stamp,checksum)
    return checksum


def files_contract(paths, cache=None):
    result={}
    for p in sorted({p.resolve() for p in paths if p and p.is_file()}):
        result[str(p)]=file_hash(p,cache)
    return result


def stage_contract(paths, settings, cache=None):
    # Keep the ordered input roles and content hashes stable after relocation.
    # Record absolute provenance separately in the manifest.
    files=[(p.name,file_hash(p,cache)) if p and p.is_file() else
           (p.name if p else None,None) for p in paths]
    return object_digest(dict(files=files,settings=settings))


def publish_file(source, destination):
    # Windows scanners/readers may briefly hold a just-written CSV or manifest.
    # Preserve the old file and surface a persistent lock rather than deleting it.
    for delay in (0,0.5,1,2,4):
        if delay:
            time.sleep(delay)
        try:
            source.replace(destination)
            return
        except PermissionError as exc:
            if delay==4:
                raise ValueError(f'Cannot publish {destination}; close any reader of this file and resume') from exc


def run(args):
    if args.threads<1: raise ValueError('--threads must be positive')
    max_edges=getattr(args,'max_proposed_edges',None)
    if max_edges is not None and max_edges<1: raise ValueError('--max-proposed-edges must be positive')
    source=checked(path_or_child(args.reviewed or args.audit,'Stage_2_output.xlsx'))
    registry=json.loads(checked(args.registry).read_text(encoding='utf-8-sig'))
    sequences=fasta(checked(args.fasta))
    report_path = candidate_report(args.orthology)[0] if getattr(args,'orthology',None) else None
    inventory = checked(getattr(args,'compartment_family_inventory',None))
    out=args.out.resolve()
    if out.exists() and not args.resume: raise ValueError('Choose a new output directory or use --resume')
    out.mkdir(parents=True,exist_ok=True)
    manifest_path=out/'post_analysis_manifest.json'
    if args.resume and not manifest_path.exists() and any(out.iterdir()):
        raise ValueError('Existing output directory lacks a post-analysis checkpoint')
    manifest=json.loads(manifest_path.read_text(encoding='utf-8')) if manifest_path.exists() else {'version':'1.0','stages':{}}
    manifest['reference_registry']={'path':str(args.registry.resolve()),'sha256':digest(args.registry),'templates':len(registry['templates'])}
    hashes={}

    def seal():
        temp=manifest_path.with_suffix('.partial')
        temp.write_text(json.dumps(manifest,indent=2,ensure_ascii=False,sort_keys=True)+'\n',encoding='utf-8')
        publish_file(temp,manifest_path)

    def stage(name,inputs,settings,outputs,action):
        contract=stage_contract(inputs,settings,hashes)
        provenance=files_contract(inputs,hashes)
        saved=manifest['stages'].get(name,{})
        if saved.get('contract')==contract and all((out/f).is_file() and digest(out/f)==saved.get('outputs',{}).get(f) for f in outputs):
            print(f'POST-ANALYSIS {name} REUSE',flush=True)
            if saved.get('status')!='complete': saved['status']='complete';seal()
            return saved['summary']
        print(f'POST-ANALYSIS {name} START',flush=True)
        order=('review','network','weighting')
        for later in order[order.index(name)+1:]:
            if later in manifest['stages']: manifest['stages'][later]['status']='stale'
        manifest['stages'][name]={'status':'running','contract':contract,'inputs':provenance}; seal()
        try:
            with tempfile.TemporaryDirectory(prefix='.post-analysis-',dir=out) as temporary:
                scratch=Path(temporary)
                summary=action(scratch)
                if stage_contract(inputs,settings,hashes)!=contract:
                    raise ValueError('Post-analysis inputs changed during '+name+'; resume with stable inputs')
                output_hashes={f:digest(scratch/f) for f in outputs}
                for f in outputs: publish_file(scratch/f,out/f)
            manifest['stages'][name]=dict(status='complete',contract=contract,inputs=provenance,outputs=output_hashes,summary=summary);seal()
            print(f'POST-ANALYSIS {name} COMPLETE',flush=True)
            return summary
        except Exception as exc:
            manifest['stages'][name]=dict(status='failed',contract=contract,inputs=provenance,error=str(exc));seal();raise

    refinement=checked(path_or_child(args.refinement,'Stage_2_posthoc_refinement.tsv'))
    architecture=checked(path_or_child(args.architecture,'final_architecture_annotations.tsv'))
    review_code=[HERE/'post_analysis.py',HERE/'family_reconciliation.py']
    if args.audit and (not refinement or not architecture):
        review_code+=[ROOT/'main/adhesome_workflow.py',*sorted((ROOT/'resource_library/annotation').glob('architecture_*.py')),
                      *sorted((CONFIG/'annotation').glob('architecture_*'))]
        review_code+=[CONFIG/'annotation'/name for name in ('family_rules.json','family_identity_rules.json','stage2_evidence_rules.json',
                      'compartment_family_inventory.csv','protein_family_architecture.tsv')]
        refinement_bundle=ROOT.parent/'schisto_pfam_cdd_reclassify'
        review_code+=sorted(p for p in refinement_bundle.iterdir() if p.is_file() and p.suffix in {'.py','.json','.tsv','.csv'})
    detail=architecture.with_name('architecture_audit_evidence.tsv') if architecture else None
    stage('review',[source,refinement,architecture,detail,report_path,inventory,*review_code]+([args.fasta] if args.audit and not architecture else []),
          {'sheet':args.sheet,'curated':bool(args.reviewed),'species_aliases':registry.get('species_aliases',{}),'species':getattr(args,'species',None)},[REVIEWED],lambda scratch:review_stage(args,source,registry,scratch))
    if args.stop_after=='review': return

    evidence_dir=args.evidence_dir or out/'unavailable_evidence'
    paths={'fasta':args.fasta,'cdd':args.cdd or evidence_dir/'domain_evidence.tsv',
        'catalysis':args.catalytic or evidence_dir/'domain_catalytic_assessment.tsv',
        'evolutionary':args.evolutionary or evidence_dir/'evolutionary_observations.json',
        'topology':args.topology or evidence_dir/'deeptmhmm_predicted_topologies.3line','policy':args.registry}
    for supplied in (args.cdd,args.catalytic,args.evolutionary,args.topology,args.evidence_fasta,args.overrides,args.alignment_anchors,args.pair_evidence): checked(supplied)
    evidence_fasta=args.evidence_fasta or (evidence_dir/'candidates.faa' if (evidence_dir/'candidates.faa').is_file() else None)
    if any(paths[k].is_file() for k in ('cdd','catalysis','evolutionary')) and evidence_fasta is None:
        raise ValueError('Saved domain/catalytic/evolutionary evidence requires its matching --evidence-fasta')
    prior_root,prior_review,prior_files=reviewed_prior(args.prior_network)
    for p in prior_files: checked(p)

    def network_stage(scratch):
        candidates=list(read_rows(out/REVIEWED,'\t'))
        for row in candidates:
            if len(sequences.get(row['protein_id'],'')) != int(float(row['length'])):
                raise ValueError('Candidate sequence missing or inconsistent with the audit: '+row['protein_id'])
        aliases=load_portable_aliases(CONFIG)
        classified=annotate_cohort(apply_classification(candidates,registry['classification'],aliases))
        annotate_workflow_modules(classified,CONFIG,aliases)
        write_tsv(scratch/CLASSIFIED,classified)
        nodes,edges,summary=reconstruct(classified,registry,sequences,prior_root,max_edges=max_edges)
        if nodes: write_rows(scratch/NODE,nodes.values())
        else:
            from build_family_requirement_assessment import csv_out
            csv_out(scratch/NODE,[],['protein_id','Species','Node_type','Orthogroup','putative_audited_family','Family_config_id','Configured_requirements','Existing_candidate_rule_ids'])
            print('No tier-eligible molecular nodes; retaining the complete classified candidate library and an empty network',flush=True)
        if edges: write_rows(scratch/EDGE,edges.values())
        else:
            from build_family_requirement_assessment import csv_out
            csv_out(scratch/EDGE,[],['Edge_ID','Species','Template_ID','Source_protein_id','Target_protein_id','requirements_json'])
        summary.update(classification_status=dict(Counter(r['Classification_replay_status'] for r in classified)),
                       tiers=dict(Counter(r['Adhesome_tier'] for r in classified)),classified_candidates=len(classified))
        return summary

    stage('network',[out/REVIEWED,args.registry,args.fasta,*prior_files,HERE/'network_reconstruction.py',HERE/'build_adhesome_reference.py',HERE/'post_analysis.py',HERE/'family_reconciliation.py',CONFIG/'post_analysis/portable_family_aliases.json',CONFIG/'annotation/family_identity_rules.json',CONFIG/'annotation/architecture_family_profiles.json',CONFIG/'annotation/family_rules.json'],{'max_proposed_edges':max_edges},
          [CLASSIFIED,NODE,EDGE],network_stage)
    if args.stop_after=='network': return

    motif_dir=args.motifs or evidence_dir/'adhesion_motif_annotations_by_family'
    if args.motifs and not (motif_dir/'index.tsv').is_file(): raise ValueError('Motif directory requires index.tsv')
    if not args.pfam_catalog.is_dir(): raise ValueError('Pfam model catalogue directory is missing: '+str(args.pfam_catalog))
    catalogue=sorted(pfam_catalog(args.pfam_catalog))

    def weighting_stage(scratch):
        compiled,network=evaluation_inputs(out/NODE,out/EDGE,registry,args.overrides)
        prior_contract=registry.get('assessment_evidence_contract',{})
        actual=files_contract([*paths.values(),*motif_dir.glob('*.tsv')],hashes)
        actual_motifs={p.name:actual[str(p.resolve())] for p in motif_dir.glob('*.tsv')}
        matches=bool(prior_review and prior_contract and not (args.overrides or args.alignment_anchors or args.pair_evidence) and
            all(actual.get(str(paths[k].resolve()))==prior_contract['files'].get(k) for k in ('fasta','cdd','catalysis','evolutionary','topology')) and
            actual_motifs==prior_contract['motif_files'] and catalogue==sorted(prior_contract['pfam_accessions']) and
            object_digest(registry['family_requirements'])==prior_contract['family_requirements_sha256'] and
            object_digest(registry['motif_policy'])==prior_contract['motif_policy_sha256'])
        print('Reviewed evidence contract: '+('exact match; retaining verified reviewed component scores' if matches else 'current evidence assessment'),flush=True)
        result=scratch/'weighted'
        params=SimpleNamespace(library=out,network=out,out=result,cache=getattr(args,'assessment_cache',None) or out/'.assessment_cache',threads=args.threads,
            overrides=args.overrides,alignment_anchors=args.alignment_anchors,pair_evidence=args.pair_evidence,rebuild_cache=False,
            compiled=compiled,network_data=network,evidence_paths=paths,evidence_fasta=evidence_fasta,registry=registry,
            pfam_catalog=args.pfam_catalog,motif_dir=motif_dir,compact=True,prior_reviewed=bool(prior_review),snapshot_matches=matches)
        evaluate(params)
        metadata=json.loads((result/'assessment_metadata.json').read_text(encoding='utf-8'))
        if evidence_fasta:
            metadata['evidence_fasta']={'path':str(evidence_fasta.resolve()),'sha256':digest(evidence_fasta)}
            (result/'assessment_metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        for name in WEIGHTED: (result/name).replace(scratch/name)
        return metadata

    anchoring=[]
    if args.alignment_anchors:
        anchoring=[args.alignment_anchors.parent/r['alignment'] for r in read_rows(args.alignment_anchors,'\t')]
    stage('weighting',[out/NODE,out/EDGE,args.registry,*paths.values(),evidence_fasta,args.overrides,args.alignment_anchors,
          args.pair_evidence,*anchoring,*sorted(motif_dir.glob('*.tsv')),*sorted(HERE.glob('*.py'))],{'pfam_accessions':catalogue},WEIGHTED,weighting_stage)
    print('Post-analysis complete:',out,flush=True)
