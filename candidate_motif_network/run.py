#!/usr/bin/env python3
"""Candidate-specific atlas evaluation using existing sequences and context."""
import argparse
import hashlib
from collections import Counter, defaultdict
import json
import logging
import math
from pathlib import Path
import re
import sys

from io_utils import context, digest, fasta, table
from context import confidence, intervals, validate
from verification import verify
from feature_evaluation import evaluate_feature, SUPPORTED
import evolutionary
import evolutionary_motif_scanner as overlay
from evolutionary_alternatives import add_alternatives

ROOT=Path(__file__).resolve().parent
AA=set('ACDEFGHIKLMNPQRSTVWYBXZJUO')
FASTA_SUFFIXES=('.fa','.faa','.fasta','.fas','.fa.gz','.faa.gz','.fasta.gz','.fas.gz')


def fasta_files(root):
    root=Path(root)
    if root.is_file():
        return [root]
    return sorted(p for p in root.rglob('*') if p.is_file() and p.name.lower().endswith(FASTA_SUFFIXES))


def family_directories(mapping):
    names={m['family'] or 'unassigned' for m in mapping}
    safe={name:re.sub(r'[^a-zA-Z0-9_-]+','_',name) for name in names}
    counts=Counter(value.casefold() for value in safe.values())
    return {name:stem if counts[stem.casefold()]==1 else
            stem+'_'+hashlib.sha256(name.encode('utf-8')).hexdigest()[:10] for name,stem in safe.items()}


def supplied_checks(checks, evidence, scope, ident, sequences, rule_id='', required_ids=()):
    """Accept traceable reviewed evidence without overriding computed contradictions."""
    provenance=[]
    for r in evidence:
        if (r.get('scope'),r.get('id'),r.get('rule_id',''))!=(scope,ident,rule_id):continue
        if not r.get('source') or not r.get('sequence_sha256'):raise ValueError('Reviewed evidence lacks source/sequence hashes')
        required=set(required_ids or [ident])
        if not required<=set(r['sequence_sha256']):raise ValueError('Reviewed evidence lacks endpoint sequence hashes')
        for protein,h in r['sequence_sha256'].items():
            if protein not in sequences or hashlib.sha256(sequences[protein].encode()).hexdigest()!=h:
                raise ValueError('Reviewed evidence sequence mismatch: '+protein)
        if r.get('status') not in ('pass','fail','unknown'):raise ValueError('Invalid reviewed evidence status')
        key=r['component']
        if checks.get(key)=='fail' and r['status']!='fail':
            provenance.append(dict(**r,application='conflicts_with_computed_failure'))
        else:checks[key]=r['status'];provenance.append(r)
    return provenance


def extract(spec, roots, out):
    targets=defaultdict(list)
    for row in spec['candidate_scan_targets']:targets[row['protein_id']].append(row)
    registry={row['protein_id']:row for row in spec.get('network_node_registry',[])}
    for ident, row in registry.items():
        if row['Node_type']=='protein':
            targets.setdefault(ident,[])
    partners=defaultdict(set)
    for pair in spec['pair_expectations']:
        a,b=pair['Source_protein_id'],pair['Target_protein_id'];partners[a].add(b);partners[b].add(a)
        if not registry:
            targets.setdefault(a,[]);targets.setdefault(b,[])
    found=defaultdict(list);files=[];discrepancies=[]
    known_suffixes={ident.rsplit('__',1)[-1] for ident in targets}
    for root in roots:
        for p in fasta_files(root):
            files.append(p)
            for ident,seq in fasta(p):
                if ident in targets:found[ident].append((seq,p))
                elif ident.rsplit('__',1)[-1] in known_suffixes:
                    discrepancies.append(dict(protein_id=ident,source=str(p),issue='suffix_only_match_not_substituted'))
    sequences={};mapping=[];qc=[]
    for i,rows in sorted(targets.items()):
        hits=found[i]; unique={s for s,p in hits}
        state='missing' if not hits else 'conflicting_sequences' if len(unique)>1 else 'resolved'
        seq=next(iter(unique)) if len(unique)==1 else ''
        if len(unique)==1 and (not seq or set(seq)-AA):state='invalid_sequence'
        if state=='resolved':sequences[i]=seq
        flags=[]
        if seq and (len(seq)<50 or not seq.startswith('M') or 'X' in seq):
            flags.append('possible_fragment_or_ambiguity_review_only')
        qc.append(dict(protein_id=i,status=state,flags=';'.join(flags),source_records=len(hits)))
        node=registry.get(i,{})
        mapping.append(dict(protein_id=i,species=node.get('Species') or ';'.join(sorted({r['Species'] for r in rows})),
            family=node.get('putative_audited_family') or ';'.join(sorted({r['Current_family'] for r in rows})),
            orthogroup=node.get('Orthogroup') or ';'.join(sorted({r['Orthogroup'] for r in rows})),
            source_family_files=';'.join(sorted({p.stem for s,p in hits})),
            sequence_length=len(seq),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest() if seq else '',source_fasta=';'.join(sorted({str(p.resolve()) for s,p in hits})),
            partners=';'.join(sorted(partners[i])),status=state))
    with (out/'candidates.faa').open('w',encoding='utf-8') as f:
        for i,s in sorted(sequences.items()):f.write('>'+i+'\n'+s+'\n')
    table(out/'candidate_mapping.tsv',mapping,list(mapping[0]))
    table(out/'sequence_qc.tsv',qc,['protein_id','status','flags','source_records'])
    table(out/'missing_sequences.tsv',[r for r in qc if r['status']!='resolved'],['protein_id','status','source_records'])
    table(out/'identifier_discrepancies.tsv',discrepancies,['protein_id','source','issue'])
    return sequences,mapping,files


def scan(spec,sequences,contexts,policy):
    rules={r['rule_id']:r for r in spec['rules']}; observations=[]
    registry={row['protein_id']:row for row in spec.get('network_node_registry',[])}
    wanted={(r['protein_id'],r['Rule_ID']) for r in spec['candidate_scan_targets']}
    wanted.update((r['protein_id'],r['Rule_ID']) for r in spec['site_requirements'])
    for i,rid in list(wanted):
        wanted.update((i,c.strip()) for c in rules[rid].get('components','').split(';') if c.strip())
    for i,rid in sorted(wanted):
        if rid not in rules:raise ValueError('Unknown atlas rule: '+rid)
        if i not in sequences:
            observations.append(dict(protein_id=i,rule_id=rid,confidence='Not evaluated',detection='missing_sequence',evaluation_status='not_evaluated',evaluation_reason='missing_sequence',checks={'sequence_present':'unknown'}));continue
        settings=policy.get('rules',{}).get(rid,{})
        gate=settings.get('role_gate')
        if registry and gate:
            node=registry[i]
            if node['Network_role']!=gate.split(';',1)[0] or node['Orthogroup']!='OG0000097':
                observations.append(dict(protein_id=i,rule_id=rid,confidence='Not evaluated',detection='not_evaluated',
                    evaluation_status='not_evaluated',evaluation_reason='curated_role_or_orthogroup_outside_rule_scope',checks={}))
                continue
        for r in evaluate_feature(rules[rid],sequences[i],contexts[i],policy):
            r['protein_id']=i;observations.append(r)
    by_key=defaultdict(list)
    for r in observations:by_key[(r['protein_id'],r['rule_id'])].append(r)
    for row in observations:
        components=[c.strip() for c in rules[row['rule_id']].get('components','').split(';') if c.strip()]
        if not components or row['protein_id'] not in sequences:continue
        # Literal component signatures must occur in order within the SAME diagnostic
        # domain. Lack of a literal signature is not loss of activity (variants exist).
        domains=row.get('matched_domains',[])
        matched=[]
        for domain in domains:
            last=domain['start']-1; chain=[]
            for component in components:
                hits=[r for r in by_key[(row['protein_id'],component)] if r.get('start') and
                      last<r['start']<=r['end']<=domain['end'] and r['context_status']!='contradicted']
                if not hits:break
                hit=min(hits,key=lambda r:r['start']);last=hit['end']
                chain.append({'rule_id':component,'start':hit['start'],'end':hit['end']})
            if len(chain)==len(components):matched.append({'domain':domain,'signatures':chain})
        row['component_signature_evidence']=matched
        row['checks']['ordered_signatures_in_same_domain']='pass' if matched else 'unknown'
        row['catalytic_signature_status']='ordered_signatures_supported' if matched else 'no_complete_literal_signature_combination'
        row['confidence'],row['observed_component_score'],row['evaluated_fraction']=confidence(row['checks'],policy.get('component_weights'))
        if row['evaluation_status']=='no_qualifying_match':row['confidence']='No qualifying match'
        if row['evaluation_status']=='not_evaluated':row['confidence']='Not evaluated'
    return observations


def pair_evidence(spec, observations, sequences, contexts, reviewed=(), weights=None, policy=None):
    by_key=defaultdict(list)
    for r in observations:by_key[(r['protein_id'],r['rule_id'])].append(r)
    output=[]
    for p in spec['pair_expectations']:
        a,b=p['Source_protein_id'],p['Target_protein_id']; evidence=[]
        for ident,field in ((a,'Expected_A_rules'),(b,'Expected_B_rules')):
            for rid in filter(None,(x.strip() for x in p[field].split(';'))):
                rows=by_key[(ident,rid)]
                evidence.append(dict(protein_id=ident,rule_id=rid,
                    observed=any(r.get('detection') in SUPPORTED and r.get('context_status')!='contradicted' for r in rows),
                    screen_satisfied=any(r.get('detection') in ('observed','domain_screen_support','topology_support','region_support') and r.get('evidence_scope')!='scaffold_context' and r.get('context_status')!='contradicted' for r in rows),
                    contradicted=bool(rows) and all(r.get('context_status')=='contradicted' for r in rows),
                    evaluated=any(r.get('evaluation_status','not_evaluated')!='not_evaluated' for r in rows),
                    evaluation_status=sorted({r.get('evaluation_status','not_evaluated') for r in rows}),
                    evidence_scopes=sorted({r.get('evidence_scope','') for r in rows}),
                    cdd_evidence_tiers=sorted({t for r in rows for t in r.get('cdd_evidence_tiers',[])}),
                    reasons=sorted({r.get('evaluation_reason','') for r in rows if r.get('evaluation_reason')}),
                    pending_requirements=sorted({t for r in rows for t in r.get('pending_requirements',[])})))
        observed_a=[r for r in evidence if r['protein_id']==a]
        observed_b=[r for r in evidence if r['protein_id']==b]
        checks={'both_sequences':'pass' if a in sequences and b in sequences else 'unknown',
                'both_endpoint_feature_screens':'pass' if observed_a and observed_b and all(r['screen_satisfied'] and not r['contradicted'] for r in evidence) else 'unknown',
                'endpoint_requirements_complete':'pass' if evidence and all(r['evaluation_status']==['supported'] for r in evidence) else 'unknown',
                'spatial_compatibility':'unknown',
                'literature_transfer':'pass' if p['Source_url'] else 'unknown',
                'required_context':'fail' if any(r['contradicted'] for r in evidence) else 'unknown'}
        compartments=[{s.strip().lower() for s in re.split(r'[,;]',contexts.get(i,{}).get('localization','')) if s.strip()} for i in (a,b)]
        checks['predicted_compartment_overlap']='pass' if compartments[0]&compartments[1] else 'unknown'
        provenance=supplied_checks(checks,reviewed,'edge',p['Edge_ID'],sequences,required_ids=(a,b))
        tier,score,coverage=confidence(checks,weights)
        if tier=='Unsupported':status='contradicted'
        elif any(r['observed'] for r in evidence):status='partial_support'
        elif any(r['evaluated'] for r in evidence):status='no_qualifying_match';tier='No qualifying match'
        else:status='not_evaluated';tier='Not evaluated'
        output.append(dict(edge_id=p['Edge_ID'],source=a,target=b,species=p['Species'],
            interaction=p['Interaction_type'],mechanism=p['Mechanism'],template=p['Template_ID'],
            confidence=tier,evaluation_status=status,evaluated_rule_count=sum(r['evaluated'] for r in evidence),
            unevaluated_rule_count=sum(not r['evaluated'] for r in evidence),
            observed_evidence_rule_count=sum(r['observed'] for r in evidence),
            satisfied_screen_rule_count=sum(r['screen_satisfied'] for r in evidence),
            observed_component_score=score,evaluated_fraction=coverage,
            checks=checks,endpoint_evidence=evidence,reviewed_evidence=provenance,evidence_origin=p['Evidence_origin'],
            literature=p['Source_url'],rule_literature=p['Rule_source_url'],context_gate=p['Context_gate'],
            interpretation='deterministic_sequence_context_evidence',**{
                k:v for k,v in overlay.claim_metadata(p,policy or {}).items() if k!='evidence_origin'}))
    return output


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--atlas',type=Path,default=ROOT/'schistosoma_adhesome_motif_pipeline_spec_evolutionary.json');p.add_argument('--fasta-dir',type=Path,action='append',required=True)
    p.add_argument('--context-dir',type=Path);p.add_argument('--policy',type=Path,default=ROOT/'policy.json')
    p.add_argument('--regions',type=Path,help='Optional reviewed region intervals and context evidence TSV')
    p.add_argument('--rule-support',type=Path,help='Optional reviewed complementary interface rule support TSV')
    p.add_argument('--pair-support',type=Path,help='Reviewed edge-specific context and evidence reference TSV')
    p.add_argument('--anchored-rescue',type=Path,help='Reviewed sequence-checked variant/structural site TSV')
    p.add_argument('--discover-aligned-alternatives',action='store_true',help='Retain exploratory aligned alternatives from supported motifs')
    p.add_argument('--evidence',type=Path,help='Optional reviewed component evidence JSON with sequence hashes and provenance')
    p.add_argument('--compare-to',type=Path,help='Previous output directory; same-cohort reporting comparison only')
    p.add_argument('--variant-register',type=Path,help='Optional TSV checked against the atlas variant library; bundled TSV checked automatically with bundled atlas')
    alignments=p.add_mutually_exclusive_group()
    alignments.add_argument('--evolutionary-alignments',type=Path,help='Manifest of existing, sequence-verified orthogroup/subgroup alignments and mapped site anchors')
    alignments.add_argument('--alignments-dir',type=Path,help='Existing OG FASTAs for unanchored comparisons')
    p.add_argument('--subgroups',type=Path,help='Optional protein_id/subgroup TSV for --alignments-dir')
    p.add_argument('--out',type=Path,required=True);p.add_argument('--resume',action='store_true')
    p.add_argument('--stop-after',choices=['prepare','context','scan','network'],default='network')
    args=p.parse_args(argv);logging.basicConfig(level=logging.INFO,format='%(asctime)s | %(message)s')
    for x in [args.atlas,args.policy,args.context_dir,args.regions,args.rule_support,args.pair_support,args.anchored_rescue,args.alignments_dir,args.subgroups,*args.fasta_dir]:
        if x is not None and not x.exists():p.error('Missing input: '+str(x))
    if args.context_dir is not None and not args.context_dir.is_dir():p.error('--context-dir must be a directory')
    if args.alignments_dir is not None and not args.alignments_dir.is_dir():p.error('--alignments-dir must be a directory')
    if args.subgroups and not args.alignments_dir:p.error('--subgroups requires --alignments-dir')
    spec=json.loads(args.atlas.read_text(encoding='utf-8-sig'));policy=json.loads(args.policy.read_text(encoding='utf-8-sig'))
    register=args.variant_register
    if register is None and args.atlas.resolve()==(ROOT/'schistosoma_adhesome_motif_pipeline_spec_evolutionary.json').resolve():
        shared=ROOT.parent/'integrin_adhesome_analysis/config/motif_annotation/schistosoma_evolutionary_motif_variants.tsv'
        local=ROOT/'schistosoma_evolutionary_motif_variants.tsv'
        register=next((path for path in (shared,local) if path.is_file()),None)
    variants=evolutionary.validate_library(spec,policy,register)
    scoring=overlay.scoring_settings(policy)
    blueprint=overlay.blueprint_scoring(policy)
    if (args.pair_support or args.anchored_rescue or args.discover_aligned_alternatives) and not blueprint:
        p.error('Pair support and alternate-site evaluation require the v2 evolutionary policy')
    if args.discover_aligned_alternatives and not (args.evolutionary_alignments or args.alignments_dir):
        p.error('--discover-aligned-alternatives requires supplied alignments')
    pair_support=overlay.load_pair_support(args.pair_support,spec['pair_expectations'])
    if (args.regions or args.rule_support) and not scoring:
        p.error('--regions and --rule-support require a deterministic evolutionary scoring policy')
    alignment_groups,alignment_files=evolutionary.alignment_inputs(args.evolutionary_alignments)
    directory_files=fasta_files(args.alignments_dir) if args.alignments_dir else []
    source_files=[args.atlas,args.policy,*[x for x in ROOT.glob('*.py') if not x.name.startswith('test_')],*alignment_files]
    source_files.extend(directory_files)
    if register:source_files.append(register)
    source_files.extend(x for x in (args.regions,args.rule_support,args.pair_support,args.anchored_rescue,args.subgroups) if x is not None)
    if args.evidence:source_files.append(args.evidence)
    if args.compare_to:source_files.extend(args.compare_to/n for n in ('candidates.faa','cytoscape_edges.tsv','execution_summary.json'))
    source_files.extend(x for root in args.fasta_dir for x in fasta_files(root))
    if args.context_dir:source_files.extend(x for x in args.context_dir.iterdir() if x.is_file())
    contract={str(x.resolve()):digest(x) for x in sorted(set(source_files))}
    if args.discover_aligned_alternatives:contract['option:discover_aligned_alternatives']=True
    out=args.out.resolve();receipt=out/'manifest.json'
    if out.exists() and not args.resume:p.error('Output exists; use --resume or a new directory')
    if receipt.exists():
        saved=json.loads(receipt.read_text())
        if saved['inputs']!=contract:p.error('Source/code/policy changed; choose a new output directory')
        for name,h in saved.get('outputs',{}).items():
            if not (out/name).is_file() or digest(out/name)!=h:p.error('Saved output changed: '+name)
    else:
        if out.exists() and any(out.iterdir()):p.error('Unsealed output directory; choose a new directory')
        out.mkdir(parents=True,exist_ok=True);saved={'inputs':contract,'stages':[],'outputs':{}}
    def stage(name,action):
        if name in saved['stages']:logging.info('%s REUSE',name);return
        logging.info('%s START',name);action();saved['stages'].append(name)
        saved['outputs']={str(x.relative_to(out)):digest(x) for x in out.rglob('*') if x.is_file() and x!=receipt}
        receipt.write_text(json.dumps(saved,indent=2),encoding='utf-8');logging.info('%s COMPLETE',name)
    weights=policy.get('component_weights',{})
    if any(not isinstance(v,(int,float)) or not math.isfinite(v) or v<=0 for v in weights.values()):
        raise ValueError('Component weights must be finite positive numbers')
    reviewed=json.loads(args.evidence.read_text()) if args.evidence else []
    def prepare():
        seq,mapping,_=extract(spec,args.fasta_dir,out)
        (out/'prepared.json').write_text(json.dumps({'mapping':mapping}),encoding='utf-8')
    stage('prepare',prepare)
    if args.stop_after=='prepare':return 0
    seq=dict(fasta(out/'candidates.faa'));mapping=json.loads((out/'prepared.json').read_text())['mapping']
    family_folders=family_directories(mapping)
    expectations={(r['protein_id'],r['Rule_ID']) for r in spec['candidate_scan_targets']+spec['site_requirements']} if blueprint else None
    rule_support=overlay.load_rule_support(args.rule_support,seq,{r['rule_id'] for r in spec['rules']},expectations)
    def join():
        ctx,issues,_=context(args.context_dir,seq) if args.context_dir else ({i:{'domains':[],'sequence_verified':False} for i in seq},[],[])
        (out/'context.json').write_text(json.dumps(ctx),encoding='utf-8')
        table(out/'context_qc.tsv',issues,['protein_id','source','issue'])
        table(out/'domain_evidence.tsv',(dict(protein_id=i,**d) for i,c in ctx.items() for d in c['domains']),
              ['protein_id','accession','name','start','end','hit_type','evalue','bitscore','superfamily','incomplete','sequence_verified','source','source_line'])
    stage('context',join)
    if args.stop_after=='context':return 0
    ctx=json.loads((out/'context.json').read_text())
    def annotate():
        rows=scan(spec,seq,ctx,policy)
        for r in rows:
            r['reviewed_evidence']=supplied_checks(r['checks'],reviewed,'feature',r['protein_id'],seq,r['rule_id'])
            if r['reviewed_evidence']:
                r['confidence'],r['observed_component_score'],r['evaluated_fraction']=confidence(r['checks'],weights)
                if 'fail' in r['checks'].values():r['context_status']='contradicted'
        (out/'observations.json').write_text(json.dumps(rows),encoding='utf-8')
        fields=['protein_id','rule_id','feature','evidence_class','detection_method','occurrence_count','start','end','residues','detection','evaluation_status','evaluation_reason','evidence_scope','context_status','confidence','observed_component_score','evaluated_fraction','checks','matched_domains','selected_architecture','domain_locus_counts','cdd_evidence_tiers','domain_screen_status','model_coverage_status','component_signature_evidence','catalytic_signature_status','pending_requirements','required_context','validation_method','acceptance_rule','literature','reviewed_evidence']
        by_family=defaultdict(list);names={m['protein_id']:m['family'] or 'unassigned' for m in mapping}
        for r in rows:by_family[names.get(r['protein_id'],'unassigned')].append(r)
        for family,items in sorted(by_family.items()):
            folder=out/'families'/family_folders[family];folder.mkdir(parents=True,exist_ok=True)
            table(folder/'motif_detections.tsv',items,fields)
            table(folder/'context_filtered.tsv',[r for r in items if r.get('context_status')=='partially_compatible'],fields)
        table(out/'failed_context.tsv',[r for r in rows if r.get('context_status')=='contradicted'],fields)
        table(out/'domain_catalytic_assessment.tsv',[r for r in rows if r.get('evidence_class') not in ('CONTEXT_SLIM','GENERIC_SLIM')],fields)
    stage('scan',annotate)
    def evolutionary_scan():
        regions=overlay.load_regions(args.regions,seq)
        groups=alignment_groups
        if directory_files:
            groups=evolutionary.directory_alignments(directory_files,args.subgroups,seq,mapping)
        items=evolutionary.evaluate(spec,seq,ctx,mapping,policy,groups,reviewed,regions)
        hits=overlay.score_hits(items,variants,policy)
        if args.anchored_rescue or args.discover_aligned_alternatives:
            add_alternatives(items,hits,spec,policy,seq,ctx,mapping,regions,reviewed,groups,
                             args.anchored_rescue,args.discover_aligned_alternatives)
            hits=overlay.score_hits(items,variants,policy)
        features=overlay.aggregate_features(items,hits,seq,policy,rule_support) if scoring else []
        (out/'evolutionary_scores.json').write_text(json.dumps({'hits':hits,'features':features}),encoding='utf-8')
        (out/'evolutionary_observations.json').write_text(json.dumps(items),encoding='utf-8')
        by_family=defaultdict(list)
        for item in items:by_family[item['family'] or 'unassigned'].append(item)
        by_family_hits=defaultdict(list)
        by_family_features=defaultdict(list)
        for hit in hits:by_family_hits[hit['family'] or 'unassigned'].append(hit)
        for feature in features:by_family_features[feature['family'] or 'unassigned'].append(feature)
        for family,records in sorted(by_family.items()):
            folder=out/'families'/family_folders[family];folder.mkdir(parents=True,exist_ok=True)
            table(folder/'evolutionary_motifs.tsv',records,evolutionary.FIELDS)
            if scoring:
                table(folder/'variant_hits.tsv',by_family_hits[family],overlay.HIT_FIELDS)
                table(folder/'candidate_variant_scores.tsv',by_family_features[family],overlay.FEATURE_FIELDS)
        (out/'evolutionary_summary.json').write_text(json.dumps(evolutionary.summary(items,variants),indent=2),encoding='utf-8')
    stage('evolutionary',evolutionary_scan)
    if args.stop_after=='scan':return 0
    rows=json.loads((out/'observations.json').read_text())
    evolutionary_rows=json.loads((out/'evolutionary_observations.json').read_text())
    def network():
        edges=pair_evidence(spec,rows,seq,ctx,reviewed,weights,policy)
        evolutionary_qc=None
        if scoring:
            scores=json.loads((out/'evolutionary_scores.json').read_text())
            scored_edges=overlay.score_edges(spec,rows,scores['hits'],seq,rule_support,policy,pair_support,scores['features'])
            table(out/'edge_variant_evidence.tsv',scored_edges,overlay.EDGE_FIELDS)
            evolutionary_qc=overlay.qc(scoring,scores['features'],scores['hits'],scored_edges)
            evolutionary_qc.update(input_candidate_count=len(mapping),sequences_loaded=len(seq),
                unresolved_candidate_status_counts=dict(Counter(m['status'] for m in mapping if m['protein_id'] not in seq)))
            (out/'scan_qc.json').write_text(json.dumps(evolutionary_qc,indent=2),encoding='utf-8')
        by_protein=defaultdict(list)
        for row in evolutionary_rows:
            if row['locus_id']:by_protein[row['protein_id']].append(row)
        for edge in edges:
            edge['evolutionary_locus_ids']=list(dict.fromkeys(r['locus_id'] for pid in (edge['source'],edge['target'])
                for r in by_protein[pid] if edge['template'] in r['edge_template_ids']))
            edge['evolutionary_score_application']='none_additive_review'
        registry=spec.get('network_node_registry',[])
        if registry:
            for edge, scored in zip(edges,scored_edges):
                edge.update({k:scored[k] for k in ('prior_edge_confidence','prior_edge_floor_0_100',
                    'source_node_type','target_node_type','pair_context_status','hypothesis_retained')})
                edge['observed_component_score']=None
            for key in ('network_node_registry','pair_context_requirements','prior_feature_evidence_ledger'):
                records=spec.get(key,[])
                if records:table(out/f'{key}.tsv',records,list(dict.fromkeys(k for r in records for k in r)))
        table(out/'cytoscape_edges.tsv',edges,list(edges[0]) if edges else ['edge_id','source','target','confidence'])
        nodes=[]
        for m in mapping:
            c=ctx.get(m['protein_id'],{});items=[r for r in rows if r['protein_id']==m['protein_id']]
            components={'identity_specificity':'unknown','architecture_completeness':'unknown',
                'functional_domain_completeness':'unknown','critical_site_conservation':'unknown',
                'localization_accessibility':'unknown',
                'sequence_context_mapping':'pass' if c.get('sequence_verified') else 'unknown',
                'sequence_feature_screen':'pass' if any(r.get('detection') in SUPPORTED and r.get('context_status')!='contradicted' for r in items) else 'unknown',
                'optional_orthology':'unknown'}
            provenance=supplied_checks(components,reviewed,'node',m['protein_id'],seq)
            tier,score,coverage=confidence(components,weights)
            nodes.append(dict(**m,identity_evidence='atlas_label_not_reclassified',localization=c.get('localization',''),
                sequence_context_verified=c.get('sequence_verified',False),domain_architecture='not_fully_evaluated',
                orthology_evidence='atlas_orthogroup_label_only',
                observed_motifs=sum(r.get('detection')=='observed' for r in items),
                context_failures=sum(r.get('context_status')=='contradicted' for r in items),
                evolutionary_locus_ids=list(dict.fromkeys(r['locus_id'] for r in by_protein[m['protein_id']])),
                evolutionary_score_application='none_additive_review',
                confidence=tier,observed_component_score=score,evaluated_fraction=coverage,
                evidence_components=components,reviewed_evidence=provenance))
        if registry:
            by_id={n['protein_id']:n for n in registry}
            for node in nodes:
                original=by_id[node['protein_id']]
                node.update(node_type=original['Node_type'],network_role=original['Network_role'],
                            blueprint_tier=original['Current_adhesome_tier'],observed_component_score=None)
            nodes.extend(dict(protein_id=r['protein_id'],species=r['Species'],family=r['putative_audited_family'],
                              node_type=r['Node_type'],network_role=r['Network_role'],
                              blueprint_tier=r['Current_adhesome_tier'],status='not_applicable_nonprotein')
                         for r in registry if r['Node_type']!='protein')
        table(out/'cytoscape_nodes.tsv',nodes,list(nodes[0]))
        rule_coverage=[]
        for rule in spec['rules']:
            rr=[r for r in rows if r['rule_id']==rule['rule_id']]
            settings=policy['rules'].get(rule['rule_id'],{})
            available=bool(rule['regex_prescreen'] or settings.get('domains') or settings.get('evaluator') or rule['feature_type']=='TOPOLOGY')
            rule_coverage.append(dict(rule_id=rule['rule_id'],automated_screen=available,
                candidates=len({r['protein_id'] for r in rr}),evaluation_counts=dict(Counter(r.get('evaluation_status','not_evaluated') for r in rr)),
                support_scope=settings.get('support_scope',''),pending_requirements=settings.get('pending_requirements',[]),
                unavailable_reason=settings.get('unavailable_reason','') if not available else ''))
        table(out/'rule_coverage.tsv',rule_coverage,list(rule_coverage[0]))
        summary=dict(status='complete',policy_version=policy['version'],atlas_candidates=len(mapping),
            graph_nodes=len(nodes),nonprotein_nodes=len(nodes)-len(mapping),
            evolutionary=json.loads((out/'evolutionary_summary.json').read_text()),
            evolutionary_scoring=evolutionary_qc,
            atlas_claim_declaration=policy.get('atlas_claim_policy',{}).get('declaration',''),
            atlas_rules=len(spec['rules']),
            extracted_candidates=len(seq),pairs=len(edges),candidate_rule_evaluations=len({(r['protein_id'],r['rule_id']) for r in rows}),
            motif_occurrences=sum(r.get('detection')=='observed' for r in rows),
            exact_topology_verified=sum(c['sequence_verified'] for c in ctx.values()),
            edge_confidence=dict(Counter(r['confidence'] for r in edges)),
            edge_evaluation_status=dict(Counter(r['evaluation_status'] for r in edges)),
            feature_evaluation_status=dict(Counter(r.get('evaluation_status','not_evaluated') for r in rows)),
            topology_supported=sum(r.get('detection')=='topology_support' for r in rows),
            rules_with_automated_screen=sum(r['automated_screen'] for r in rule_coverage),
            failed_context_occurrences=sum(r.get('context_status')=='contradicted' for r in rows),
            unautomated_rules=[r['rule_id'] for r in rule_coverage if not r['automated_screen']],
            limitations=['Domain-profile matches, region context and exact-site/interface evidence are separate evidence scopes.',
                        'Specific, non-specific and superfamily CDD evidence remain distinguished; model coverage is unavailable in these hit tables.',
                        'Outstanding site-alignment, accessibility and regulatory-state requirements are listed per rule; optional missing data do not lower confidence.'])
        (out/'execution_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
        print(json.dumps(summary,indent=2))
    stage('network',network)
    stage('verification',lambda:verify(out,args.compare_to))
    return 0


if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,KeyError,OSError) as exc:
        logging.error('%s',exc);sys.exit(1)
