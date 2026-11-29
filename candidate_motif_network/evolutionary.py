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

AA=set('ACDEFGHIKLMNPQRSTVWYBXZJUO')
FIELDS=['protein_id','species','family','orthogroup','subgroup_or_paralog_clade',
        'parent_rule_id','variant_id','matched_sequence','start_aa','end_aa','locus_id',
        'feature_types','candidate_role','edge_template_ids','evaluation_status',
        'domain_or_topology_region','context_checks','structural_context_status',
        'homologous_alignment_position','alignment_support','motif_conservation_status',
        'scoring_eligible','score_application','exploratory_metal_site_variant',
        'regex_hits','alignment_rescue_proposals','reviewed_evidence','provenance']


def validate_library(spec, policy, register=None):
    variants=spec.get('evolutionary_motif_library',[])
    rules={r['rule_id']:r for r in spec['rules']}
    ids={v['variant_id']:v for v in variants}
    if len(ids)!=len(variants):raise ValueError('Duplicate evolutionary variant ID')
    for v in variants:
        if v['parent_rule_id'] not in rules:raise ValueError('Unknown evolutionary parent rule')
        if v.get('may_directly_establish_binding_edge') is not False:
            raise ValueError('Evolutionary patterns must not directly establish an edge')
        if v.get('evidence_class')!='candidate_pattern_only':raise ValueError('Variant library must contain candidate patterns, not observations')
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


def verify_alignments(groups,sequences,mapping,rules):
    """Only exact full proteins or declared exact sequence regions can be compared."""
    index={m['protein_id']:m for m in mapping};prepared=[]
    for group in groups:
        pairs=list(fasta(group['alignment']));aligned=dict(pairs);members=group['members']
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


def region_checks(rid,seq,ctx,a,b,policy):
    top=ctx.get('topology','');tm=intervals(top,'M')
    checks={'topology':'unknown','region':'unknown','domain_region':'unknown'}
    if not top or not ctx.get('sequence_verified'):return checks
    checks['topology']='pass' if rid=='ECM_RGD' or len(tm)==1 else 'fail'
    fragment=seq[a-1:b]
    if rid=='ITGA_GFFKR':
        tail=re.search('GFF.R',fragment)
        if tail:
            x=a+tail.start();y=a+tail.end()-1
            window=policy.get('evolutionary_runtime',{}).get('alpha_juxtamembrane_max_offset',20)
            checks['region']='pass' if len(tm)==1 and 0<x-tm[0][1]<=window and set(top[x-1:y])=={'I'} else 'fail'
        else:checks['region']='fail'
    elif rid in ('ITGB_NPXY_PROX','ITGB_NXXY_DIST'):
        valid=len(tm)==1 and a>tm[0][1] and set(top[a-1:b])=={'I'}
        proximal=[m for m in re.finditer('NP.[YF]',seq) if len(tm)==1 and m.start()>=tm[0][1] and set(top[m.start():m.end()])=={'I'}]
        ordered=(bool(proximal) and a==proximal[0].start()+1) if rid=='ITGB_NPXY_PROX' else any(m.end()<a for m in proximal)
        checks['region']='pass' if valid and ordered else 'fail'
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
    if rid=='ECM_RGD':checks['secretory_signal']='pass' if cleavage else 'unknown'
    return checks


def reviewed_checks(reviewed,ident,rid,sequence,checks,start,end):
    records=[]
    for row in reviewed:
        if (row.get('scope'),row.get('id'),row.get('rule_id'))!=('evolutionary',ident,rid):continue
        if row.get('component') not in ('family_architecture','structural_context','partner_interface'):
            raise ValueError('Unsupported evolutionary reviewed component')
        if row['component']!='family_architecture':
            if not row.get('start_aa') or not row.get('end_aa'):
                raise ValueError('Site-specific evolutionary review requires exact locus coordinates')
            if (row['start_aa'],row['end_aa'])!=(start,end):continue
        if (not row.get('source') or row.get('sequence_sha256',{}).get(ident)!=hashlib.sha256(sequence.encode()).hexdigest()
                or row.get('status') not in ('pass','fail','unknown')):raise ValueError('Evolutionary review lacks valid provenance')
        component=row['component']
        if checks.get(component)!='fail':checks[component]=row['status']
        records.append(row)
    return records


def evaluate(spec,sequences,contexts,mapping,policy,groups=(),reviewed=()):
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
    for (ident,rid),roles in sorted(targets.items()):
        if rid not in by_rule:continue
        m=lookup[ident];seq=sequences.get(ident,'');hits=[]
        for variant in by_rule[rid]:
            if variant['role'] not in roles:continue
            for hit in re.finditer('(?=('+variant['regex']+'))',seq):
                if not hit.group(1):raise ValueError('Empty variant occurrence')
                hits.append(dict(variant_id=variant['variant_id'],start=hit.start(1)+1,end=hit.end(1),
                    residues=hit.group(1),regex=variant['regex'],feature_type=variant['feature_type'],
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
                for other in output:
                    oid=other['protein_id']
                    if other['parent_rule_id']!=rid or oid not in group['columns']:continue
                    aligned=group['aligned'][oid][a-1:b]
                    if not aligned or any(x in aligned for x in '-.XBZJ'):continue
                    if other['context_checks'].get('family_role')!='pass':continue
                    assessable.add(oid)
                    if other['evaluation_status']=='CONTRADICTED':continue
                    for h in other['regex_hits']:
                        oc=group['columns'][oid]
                        if oc.get(h['start'])==a and oc.get(h['end'])==b:matched.add(oid)
                species={group['members'][i]['species'] for i in matched}
                supports.append(dict(orthogroup=group['orthogroup'],subgroup=group['subgroup'],
                    start_column=a,end_column=b,alignment_sha256=group['alignment_sha256'],
                    matched_proteins=sorted(matched),assessable_proteins=sorted(assessable),matched_species=sorted(species),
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
                for other in output:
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
