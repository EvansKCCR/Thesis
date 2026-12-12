"""Additive variant evidence; never changes canonical observations or scores."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re

from context import intervals
from domain_evidence import eligible, matches
from io_utils import digest, fasta
from evolutionary_motif_scanner import apply_checks, blueprint_scoring, interval_checks, read_tsv

AA=set('ACDEFGHIKLMNPQRSTVWYBXZJUO')
STANDARD_AA=set('ACDEFGHIKLMNPQRSTVWY')
PATTERN_CLASSES={'candidate_pattern_only','canonical_reference_screen','degenerate','physicochemical','exploratory'}
INTEGRIN_AND_ECM={'ITGA_FG_GAP','ITGA_GFFKR','ITGB_BETA_I','ITGB_MIDAS','ITGB_NPXY_PROX',
                  'ITGB_NXXY_DIST','ITGB_TM_TAIL','ECM_RGD','ECM_PHSRN'}
FIELDS=['protein_id','species','family','orthogroup','subgroup_or_paralog_clade',
        'parent_rule_id','variant_id','matched_sequence','start_aa','end_aa','locus_id',
        'feature_types','candidate_role','edge_template_ids','evaluation_status',
        'domain_or_topology_region','context_checks','structural_context_status',
        'homologous_alignment_position','alignment_support','motif_conservation_status',
        'scoring_eligible','score_application','exploratory_metal_site_variant',
        'regex_hits','alternative_hits','alignment_rescue_proposals','reviewed_evidence','provenance',
        'deterministic_variant_score','network_eligible','network_score','missing_gates','evidence_unit']


def validate_library(spec, policy, register=None):
    variants=spec.get('evolutionary_motif_library',[])
    rules={r['rule_id']:r for r in spec['rules']}
    ids={v['variant_id']:v for v in variants}
    if len(ids)!=len(variants):raise ValueError('Duplicate evolutionary variant ID')
    registry=spec.get('network_node_registry',[])
    if registry:
        if not blueprint_scoring(policy):raise ValueError('The v2 network blueprint requires its matching scoring policy')
        nodes={n['protein_id']:n for n in registry}
        edges={r['Edge_ID']:r for r in spec['pair_expectations']}
        requirements={r['Edge_ID'] for r in spec.get('pair_context_requirements',[])}
        if len(nodes)!=len(registry) or len(edges)!=len(spec['pair_expectations']) or requirements!=edges.keys():
            raise ValueError('Network atlas contains duplicate or inconsistent node, edge or requirement identifiers')
        for row in spec['candidate_scan_targets']+spec['site_requirements']:
            ident=row['protein_id']
            role=row.get('Network_role',row.get('Role'))
            if ident not in nodes or nodes[ident]['Node_type']!='protein' or role!=nodes[ident]['Network_role']:
                raise ValueError(f'Candidate scan target disagrees with the curated protein role: {ident}')
        for edge in edges.values():
            for side in ('Source','Target'):
                ident=edge[f'{side}_protein_id']
                if ident not in nodes or edge[f'{side}_node_type']!=nodes[ident]['Node_type']:
                    raise ValueError(f'Network edge endpoint type disagrees with its node: {ident}')
    for v in variants:
        if v['parent_rule_id'] not in rules:raise ValueError('Unknown evolutionary parent rule')
        if v.get('may_directly_establish_binding_edge') is not False:
            raise ValueError('Evolutionary patterns must not directly establish an edge')
        if v.get('evidence_class') not in PATTERN_CLASSES:raise ValueError('Variant library must contain candidate patterns, not observations')
        regex=re.compile(v['regex'])
        if regex.match(''):raise ValueError('Empty evolutionary regex: '+v['variant_id'])
    if variants:
        window=policy.get('evolutionary_runtime',{}).get('alpha_juxtamembrane_max_offset',20)
        if type(window) is not int or window<1:raise ValueError('Alpha juxtamembrane window must be a positive integer')
        for rid,r in rules.items():
            expected={v['variant_id'] for v in variants if v['parent_rule_id']==rid}
            for declared in (r.get('evolutionary_variant_ids',[]),policy.get('rules',{}).get(rid,{}).get('evolutionary_variant_ids',[])):
                if set(declared)!=expected:raise ValueError('Evolutionary rule/library mapping differs: '+rid)
        config=policy.get('evolutionary_variation_policy',{})
        for key in ('preserve_existing_evaluators','preserve_original_component_weights',
                    'preserve_original_scoring_assumptions','require_alignment_for_conservation_claim'):
            if config.get(key) is not True:raise ValueError('Unsupported evolutionary policy: '+key)
    if register:
        with Path(register).open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
        if len(rows)!=len(ids) or {r['variant_id'] for r in rows}!=set(ids):raise ValueError('Variant TSV/JSON cohort differs')
        for row in rows:
            for key in ('regex','parent_rule_id','role','feature_group','feature_type'):
                if row[key]!=ids[row['variant_id']][key]:raise ValueError('Variant TSV/JSON mismatch: '+row['variant_id']+'/'+key)
            for key in ('scoring_mode','scoring_policy','evidence_unit','match_status','evidence_class'):
                if key in row and row[key]!=ids[row['variant_id']].get(key):
                    raise ValueError('Variant TSV/JSON mismatch: '+row['variant_id']+'/'+key)
    return variants


def alignment_inputs(path):
    if path is None:return [],[]
    document=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if document.get('version')!='1.0':raise ValueError('Evolutionary alignment manifest requires version 1.0')
    groups=document['alignments'];files=[Path(path)]
    seen=set()
    for group in groups:
        key=(group['orthogroup'],group['subgroup'])
        if not all(key) or key in seen:raise ValueError('Missing/duplicate orthogroup and subgroup')
        seen.add(key)
        group['alignment']=str((Path(path).resolve().parent/group['alignment']).resolve())
        if not Path(group['alignment']).is_file():raise ValueError('Missing supplied alignment: '+group['alignment'])
        files.append(Path(group['alignment']))
    return groups,files


def directory_alignments(paths, subgroup_path, sequences, mapping):
    """Import unanchored comparisons from existing whole-group alignment files."""
    atlas={m['protein_id']:m for m in mapping}
    subgroups={}
    for row in read_tsv(subgroup_path, ('protein_id','subgroup')):
        protein=row['protein_id']
        if protein in subgroups or not row['subgroup'].strip():
            raise ValueError(f'Empty or duplicate alignment subgroup for {protein}')
        subgroups[protein]=row['subgroup'].strip()
    result=[]
    seen=set()
    for path in paths:
        group_id=re.search(r'OG\d+',path.name)
        if not group_id:
            continue
        orthogroup=group_id.group()
        if orthogroup in seen:
            raise ValueError(f'Multiple alignments for {orthogroup}; use --evolutionary-alignments to declare subgroups')
        seen.add(orthogroup)
        members=defaultdict(dict)
        for protein,_ in fasta(path):
            if protein not in sequences or orthogroup not in atlas[protein]['orthogroup'].split(';'):
                continue
            item=atlas[protein]
            subgroup=subgroups.get(protein,'unassigned')
            members[subgroup][protein]={'species':item['species'],'sequence_sha256':item['sequence_sha256']}
        for subgroup,cohort in sorted(members.items()):
            result.append(dict(orthogroup=orthogroup,subgroup=subgroup,alignment=str(path),members=cohort,
                               allow_other_members=True,anchors=[]))
    return result


def verify_alignments(groups,sequences,mapping,rules):
    """Only exact full proteins or declared exact sequence regions can be compared."""
    index={m['protein_id']:m for m in mapping};prepared=[]
    for group in groups:
        members=group['members']
        pairs=list(fasta(group['alignment']))
        if group.get('allow_other_members') and not group.get('anchors'):
            pairs=[(ident,seq) for ident,seq in pairs if ident in members]
        aligned=dict(pairs)
        if not pairs or len(aligned)!=len(pairs) or set(aligned)!=set(members):
            raise ValueError('Alignment IDs must uniquely match declared members')
        if len({len(s) for s in aligned.values()})!=1:raise ValueError('Unequal evolutionary alignment row lengths')
        columns={}
        for ident,row in members.items():
            if ident not in sequences:raise ValueError('Alignment member not in exact candidate FASTA: '+ident)
            m=index[ident];seq=sequences[ident];a=row.get('start_aa',1);b=row.get('end_aa',len(seq))
            if group['orthogroup'] not in m['orthogroup'].split(';'):raise ValueError('Alignment orthogroup conflicts with atlas: '+ident)
            if not row.get('species') or row['species']!=m['species']:raise ValueError('Alignment species conflicts with atlas: '+ident)
            if row.get('sequence_sha256')!=hashlib.sha256(seq.encode()).hexdigest():raise ValueError('Alignment sequence hash mismatch: '+ident)
            if not isinstance(a,int) or not isinstance(b,int) or not 1<=a<=b<=len(seq):raise ValueError('Invalid alignment region coordinates')
            text=aligned[ident]
            if set(text)-AA-set('-.') or text.replace('-','').replace('.','')!=seq[a-1:b]:
                raise ValueError('Aligned residues differ from source sequence: '+ident)
            pos=a-1;cols={}
            for column,residue in enumerate(text,1):
                if residue not in '-.':pos+=1;cols[pos]=column
            columns[ident]=cols
        width=len(next(iter(aligned.values())))
        for anchor in group.get('anchors',[]):
            if (anchor['parent_rule_id'] not in rules or not anchor.get('source') or
                    not 1<=anchor['start_column']<=anchor['end_column']<=width):raise ValueError('Invalid homologous-site anchor')
        prepared.append(dict(group,aligned=aligned,columns=columns,alignment_sha256=digest(group['alignment'])))
    return prepared


def region_checks(rid,seq,ctx,a,b,policy,alternative=False):
    blueprint=blueprint_scoring(policy)
    top=ctx.get('topology','');tm=intervals(top,'M')
    checks={'topology':'unknown','region':'unknown','domain_region':'unknown'}
    if blueprint and rid not in INTEGRIN_AND_ECM:
        settings=policy.get('rules',{}).get(rid,{})
        domains=[d for d in eligible(ctx,policy) if any(matches(p,d) for p in settings.get('domains',[]))]
        if domains and settings.get('inside_domain'):
            checks['region']='pass' if any(d['start']<=a<=b<=d['end'] for d in domains) else 'fail'
        if settings.get('before_domains'):
            boundaries=[d['start'] for d in eligible(ctx,policy) if any(matches(p,d) for p in settings['before_domains'])]
            if boundaries:checks['region']='pass' if b<min(boundaries) else 'fail'
        return checks
    if not top or not ctx.get('sequence_verified'):return checks
    checks['topology']='pass' if rid in ('ECM_RGD','ECM_PHSRN') or len(tm)==1 else 'fail'
    fragment=seq[a-1:b]
    if rid=='ITGA_GFFKR':
        tail=re.search(r'G[FY][FY][ACDEFGHIKLMNPQRSTVWY][RK]' if blueprint else 'GFF.R',fragment)
        if tail or alternative:
            x,y=(a+tail.start(),a+tail.end()-1) if tail else (a,b)
            window=policy.get('deterministic_evolutionary_scoring',{}).get(
                'alpha_juxtamembrane_max_offset',policy.get('evolutionary_runtime',{}).get('alpha_juxtamembrane_max_offset',20))
            checks['region']='pass' if len(tm)==1 and 0<x-tm[0][1]<=window and set(top[x-1:y])=={'I'} else 'fail'
        else:checks['region']='fail'
    elif rid in ('ITGB_NPXY_PROX','ITGB_NXXY_DIST'):
        valid=len(tm)==1 and a>tm[0][1] and set(top[a-1:b])=={'I'}
        proximal=[m for m in re.finditer('NP.[YF]',seq) if len(tm)==1 and m.start()>=tm[0][1] and set(top[m.start():m.end()])=={'I'}]
        ordered=(bool(proximal) and a==proximal[0].start()+1) if rid=='ITGB_NPXY_PROX' else any(m.end()<a for m in proximal)
        if alternative and rid=='ITGB_NPXY_PROX':
            ordered=not proximal or a<=proximal[0].start()+1
        checks['region']='pass' if valid and (ordered or (blueprint and rid=='ITGB_NXXY_DIST')) else 'fail'
        if rid=='ITGB_NXXY_DIST' and policy.get('deterministic_evolutionary_scoring'):
            earlier=[m for m in proximal if m.end()<a]
            interval=seq[earlier[-1].end():a-1] if earlier else ''
            limit=policy['deterministic_evolutionary_scoring'].get('distal_st_max_spacing',70)
            checks['distal_spacing']=('pass' if earlier and len(interval)<=limit and any(x in 'ST' for x in interval)
                                     else 'unknown' if blueprint else 'fail')
    elif rid=='ITGB_TM_TAIL':
        checks['region']='pass' if len(tm)==1 and a<=tm[0][1]<b and set(top[tm[0][1]:b])=={'I'} else 'fail'
    else:
        checks['region']='pass' if set(top[a-1:b])=={'O'} and (not tm or b<tm[0][0]) else 'fail'
    if rid.startswith('ITGA'):pattern=r'FG.GAP|Int_alpha|integrin.alpha'
    elif rid=='ITGB_BETA_I':pattern=r'EGF|integrin.*cys'  # Cys pattern is an EGF-region screen, not beta-I identity.
    elif rid=='ITGB_MIDAS':pattern=r'^(INB|Integrin_beta|vWFA)( |$)'
    elif rid.startswith('ITGB'):pattern=r'INB|Integrin_beta'
    else:pattern=None
    domains=[d for d in eligible(ctx,policy) if pattern and matches(pattern,d)]
    if domains:
        inside=rid in ('ITGA_FG_GAP','ITGB_BETA_I','ITGB_MIDAS')
        checks['domain_region']='pass' if not inside or any(d['start']<=a<=b<=d['end'] for d in domains) else 'fail'
    cleavage=(ctx.get('signalp') or {}).get('cleavage_after')
    if cleavage:checks['after_signal_peptide']='pass' if a>cleavage else 'fail'
    if rid in ('ECM_RGD','ECM_PHSRN'):checks['secretory_signal']='pass' if cleavage else 'unknown'
    return checks


def reviewed_checks(reviewed,ident,rid,sequence,checks,start,end):
    records=[]
    for row in reviewed:
        if (row.get('scope'),row.get('id'),row.get('rule_id'))!=('evolutionary',ident,rid):continue
        if row.get('component') not in ('family_architecture','structural_context','partner_interface','functional_site','accessibility'):
            raise ValueError('Unsupported evolutionary reviewed component')
        if row['component']!='family_architecture':
            if not row.get('start_aa') or not row.get('end_aa'):
                raise ValueError('Site-specific evolutionary review requires exact locus coordinates')
            if (row['start_aa'],row['end_aa'])!=(start,end):continue
        if (not row.get('source') or row.get('sequence_sha256',{}).get(ident)!=hashlib.sha256(sequence.encode()).hexdigest()
                or row.get('status') not in ('pass','fail','unknown')):raise ValueError('Evolutionary review lacks valid provenance')
        component=row['component']
        if checks.get(component)!='fail' and row['status']!='unknown':checks[component]=row['status']
        records.append(row)
    return records


def evaluate(spec,sequences,contexts,mapping,policy,groups=(),reviewed=(),regions=None):
    variants=validate_library(spec,policy);rules={r['rule_id']:r for r in spec['rules']}
    groups=verify_alignments(groups,sequences,mapping,rules)
    by_rule=defaultdict(list)
    for v in variants:by_rule[v['parent_rule_id']].append(v)
    targets=defaultdict(set);templates=defaultdict(set)
    for r in spec['candidate_scan_targets']:targets[(r['protein_id'],r['Rule_ID'])].add(r.get('Network_role',''))
    for r in spec['site_requirements']:
        targets[(r['protein_id'],r['Rule_ID'])].add(r.get('Role',''))
        templates[(r['protein_id'],r['Rule_ID'])].add(r.get('Template_ID',''))
    lookup={m['protein_id']:m for m in mapping};output=[]
    regions=regions or {}
    blueprint=blueprint_scoring(policy)
    for (ident,rid),roles in sorted(targets.items()):
        if rid not in by_rule and not blueprint:continue
        m=lookup[ident];seq=sequences.get(ident,'');hits=[]
        for variant in by_rule[rid]:
            if variant['role'] not in roles:continue
            for hit in re.finditer('(?=('+variant['regex']+'))',seq):
                if not hit.group(1):raise ValueError('Empty variant occurrence')
                if blueprint and set(hit.group(1))-STANDARD_AA:continue
                hits.append(dict(variant_id=variant['variant_id'],start=hit.start(1)+1,end=hit.end(1),
                    residues=hit.group(1),regex=variant['regex'],feature_type=variant['feature_type'],
                    feature_group=variant['feature_group'],region_types=variant.get('region_types',[]),
                    provenance=variant['provenance']))
        # Connected overlapping intervals form one locus within the parent feature.
        loci=[]
        for hit in sorted(hits,key=lambda h:(h['start'],h['end'],h['variant_id'])):
            if loci and hit['start']<=max(h['end'] for h in loci[-1]):loci[-1].append(hit)
            else:loci.append([hit])
        for number,locus in enumerate(loci or [[]],1):
            a=min((h['start'] for h in locus),default=0);b=max((h['end'] for h in locus),default=0)
            checks=region_checks(rid,seq,contexts.get(ident,{}),a,b,policy) if locus else {}
            checks.update(family_role='pass' if any(v['role'] in roles for v in by_rule[rid]) else 'unknown',
                          family_architecture='unknown',structural_context='unknown',partner_interface='unknown')
            provenance=reviewed_checks(reviewed,ident,rid,seq,checks,a,b) if seq else []
            if policy.get('deterministic_evolutionary_scoring'):
                for hit in locus:
                    local=region_checks(rid,seq,contexts.get(ident,{}),hit['start'],hit['end'],policy)
                    local.update(family_architecture='unknown')
                    hit['reviewed_evidence']=reviewed_checks(reviewed,ident,rid,seq,local,hit['start'],hit['end'])
                    curated,sources=interval_checks(rid,hit,regions.get(ident,[]),seq,
                        policy['deterministic_evolutionary_scoring'])
                    apply_checks(local,curated)
                    hit['context_checks']=local
                    hit['interval_sources']=sources
            status=('NOT_EVALUATED' if not seq or checks['family_role']!='pass' else 'NO_QUALIFYING_MATCH' if not locus
                    else 'CONTRADICTED' if 'fail' in checks.values() else 'PRESCREEN_ONLY')
            output.append(dict(protein_id=ident,species=m['species'],family=m['family'],orthogroup=m['orthogroup'],
                subgroup_or_paralog_clade='',parent_rule_id=rid,variant_id=';'.join(sorted({h['variant_id'] for h in locus})),
                matched_sequence=seq[a-1:b] if a else '',start_aa=a or '',end_aa=b or '',
                locus_id=f'{ident}:{rid}:{number}' if a else '',feature_types=sorted({h['feature_type'] for h in locus}),
                candidate_role=';'.join(sorted(roles)),edge_template_ids=sorted(templates[(ident,rid)]- {''}),
                evaluation_status=status,domain_or_topology_region=rules[rid]['sequence_region'],context_checks=checks,
                structural_context_status=checks['structural_context'],homologous_alignment_position=[],alignment_support=[],
                motif_conservation_status='NOT_EVALUATED',scoring_eligible=False,score_application='none_additive_review',
                exploratory_metal_site_variant=rid=='ITGB_MIDAS' and any(re.search('D.S.T',h['residues']) for h in locus),
                regex_hits=locus,alignment_rescue_proposals=[],reviewed_evidence=provenance,
                provenance={'variant_source':'evolutionary_motif_library','sequence_sha256':m['sequence_sha256'],
                            'orthogroup_source':'atlas_label; supplied alignment checks exact group membership'}))
    rows_by_rule_role=defaultdict(list)
    for row in output:
        rows_by_rule_role[row['parent_rule_id'],row['candidate_role']].append(row)
    for row in output:
        if not row['start_aa']:continue
        ident=row['protein_id'];rid=row['parent_rule_id'];supports=[];seen=set()
        for group in groups:
            if ident not in group['columns']:continue
            # Compare each retained pattern span; long junction aliases cannot erase short-site evidence.
            for hit in row['regex_hits']:
                cols=group['columns'][ident];a=cols.get(hit['start']);b=cols.get(hit['end'])
                if not a or not b:continue
                key=(group['orthogroup'],group['subgroup'],a,b)
                if key in seen:continue
                seen.add(key)
                anchors=[v for v in group.get('anchors',[]) if v['parent_rule_id']==rid and v['start_column']<=a<=b<=v['end_column']]
                matched=set();assessable=set()
                role_rows=rows_by_rule_role[rid,row['candidate_role']]
                group_peers={r['protein_id'] for r in role_rows if r['protein_id'] in group['columns']}
                if blueprint and group['subgroup']=='unassigned' and any(
                    n>1 for n in Counter(group['members'][p]['species'] for p in group_peers).values()):
                    continue
                for other in role_rows:
                    oid=other['protein_id']
                    if other['parent_rule_id']!=rid or oid not in group['columns']:continue
                    aligned=group['aligned'][oid][a-1:b]
                    if not aligned or any(x in aligned for x in '-.XBZJ'):continue
                    if other['context_checks'].get('family_role')!='pass':continue
                    assessable.add(oid)
                    for h in other['regex_hits']:
                        if ('fail' in h.get('context_checks',other['context_checks']).values()):continue
                        oc=group['columns'][oid]
                        if oc.get(h['start'])==a and oc.get(h['end'])==b:matched.add(oid)
                species={group['members'][i]['species'] for i in matched}
                supports.append(dict(orthogroup=group['orthogroup'],subgroup=group['subgroup'],
                    start_column=a,end_column=b,alignment_sha256=group['alignment_sha256'],
                    start_aa=hit['start'],end_aa=hit['end'],
                    matched_proteins=sorted(matched),assessable_proteins=sorted(assessable),matched_species=sorted(species),
                    assessable_species_by_protein={i:group['members'][i]['species'] for i in sorted(assessable)},
                    anchors=anchors,pattern_fraction=len(matched)/len(assessable) if assessable else None,
                    status='ALIGNED_PATTERN_SUPPORT' if anchors and len(species)>=2 else
                           'UNANCHORED_ALIGNMENT' if not anchors else 'INSUFFICIENT_SPECIES_SUPPORT'))
        row['alignment_support']=supports
        row['homologous_alignment_position']=[{k:s[k] for k in ('orthogroup','subgroup','start_column','end_column')} for s in supports]
        row['subgroup_or_paralog_clade']=';'.join(sorted({s['subgroup'] for s in supports}))
        if supports:row['motif_conservation_status']='ALIGNED_PATTERN_SUPPORT' if any(s['status']=='ALIGNED_PATTERN_SUPPORT' for s in supports) else 'UNRESOLVED'
        row['scoring_eligible']=bool(row['evaluation_status']=='PRESCREEN_ONLY' and
            row['motif_conservation_status']=='ALIGNED_PATTERN_SUPPORT' and
            all(x=='pass' for x in row['context_checks'].values()) and not row['exploratory_metal_site_variant'])
        if row['scoring_eligible']:row['evaluation_status']='CONTEXT_AND_ALIGNMENT_SUPPORTED'
    # Divergent aligned sites are review proposals, never automatic motif/function rescues.
    for row in output:
        if row['evaluation_status']!='NO_QUALIFYING_MATCH':continue
        ident=row['protein_id'];rid=row['parent_rule_id'];seen=set()
        for group in groups:
            if ident not in group['columns']:continue
            reverse={column:pos for pos,column in group['columns'][ident].items()}
            for anchor in group.get('anchors',[]):
                if anchor['parent_rule_id']!=rid:continue
                a=anchor['start_column'];b=anchor['end_column'];span=group['aligned'][ident][a-1:b]
                if not span or any(c in span for c in '-.XBZJ'):continue
                witnesses=[]
                for other in rows_by_rule_role[rid,row['candidate_role']]:
                    oid=other['protein_id']
                    if (other['parent_rule_id']!=rid or oid not in group['columns'] or oid==ident or
                        other['species']==row['species'] or other['evaluation_status']=='CONTRADICTED'):continue
                    oc=group['columns'][oid]
                    if any(oc.get(h['start'])==a and oc.get(h['end'])==b for h in other['regex_hits']):witnesses.append(oid)
                if not witnesses:continue
                start=reverse[a];end=reverse[b];key=(group['orthogroup'],group['subgroup'],start,end)
                if key in seen:continue
                seen.add(key)
                checks=region_checks(rid,sequences[ident],contexts.get(ident,{}),start,end,policy)
                if 'fail' in checks.values():continue
                row['alignment_rescue_proposals'].append(dict(start_aa=start,end_aa=end,residues=span,
                    orthogroup=group['orthogroup'],subgroup=group['subgroup'],start_column=a,end_column=b,
                    alignment_sha256=group['alignment_sha256'],anchor=anchor,pattern_bearing_members=sorted(set(witnesses)),
                    context_checks=checks,status='DIVERGENT_ALIGNED_SITE_REVIEW',scoring_eligible=False))
    return output


def summary(rows, variants):
    return dict(patterns=len(variants),parent_rules=len({v['parent_rule_id'] for v in variants}),
        evaluated_candidate_rules=len({(r['protein_id'],r['parent_rule_id']) for r in rows}),
        unique_loci=sum(bool(r['start_aa']) for r in rows),
        raw_pattern_hits=sum(len(r['regex_hits']) for r in rows),
        status_counts=dict(Counter(r['evaluation_status'] for r in rows)),
        conservation_counts=dict(Counter(r['motif_conservation_status'] for r in rows)),
        scoring_eligible_loci=sum(r['scoring_eligible'] for r in rows),
        alignment_rescue_proposals=sum(len(r['alignment_rescue_proposals']) for r in rows),
        canonical_scores_changed=False,alignment_rescue='anchored divergent-site review only; no automatic functional rescue')
