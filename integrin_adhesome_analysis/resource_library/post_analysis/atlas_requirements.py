"""Evaluate only current endpoint requirements using the existing atlas detectors."""
from collections import defaultdict
import json
import re

from atlas_feature_evaluation import evaluate_feature, SUPPORTED as DETECTED
from family_requirement_policy import ABSENT, CONFLICT, PARTIAL, PENDING, PRESCREEN, SUPPORTED, resolve
from family_requirement_sources import coordinates


def assess_endpoints(features,nodes,sequences,topologies,atlas_hits,legacy,catalysis,registry):
    rules={r['rule_id']:r for r in registry['motif_rules']}
    policy=registry['motif_policy']
    calculated={}
    wanted={(f['protein_id'],f['Requirement']) for f in features.values()
            if f['Endpoint']!='PAIR' and f.get('evidence_reuse')=='current assessment required'}
    for protein,rid in sorted(wanted):
        seq=sequences.get(protein,''); node=nodes[protein]
        if not seq:
            calculated[protein,rid]=[]; continue
        inherited=list(legacy.get((protein,rid),[]))+list(catalysis.get((protein,rid),[]))
        if inherited:
            calculated[protein,rid]=inherited; continue
        records=[]
        if rid.startswith('DOMAIN_PRESCREEN:'):
            pattern=rid.partition(':')[2]
            for hit in re.finditer(r'(PF\d{5}(?:\.\d+)?):(\d+)-(\d+)',node['Pfam_architecture']):
                pos=coordinates(hit[2],hit[3],len(seq))
                if pos and re.search(pattern,hit[1],re.I):
                    records.append(dict(state=PARTIAL,start=pos[0],end=pos[1],mechanism=rid,source='Current Pfam component screen',model=hit[1]))
            for hit in atlas_hits.get(protein,[]):
                if re.search(pattern,hit['accession'],re.I) or re.search(pattern,hit['name'],re.I):
                    records.append(dict(state=PARTIAL,start=hit['start'],end=hit['end'],mechanism=rid,source='Sequence-matched CDD component screen',model=hit['accession']))
        elif rid in rules:
            settings=policy.get('rules',{}).get(rid,{})
            gate=settings.get('role_gate','')
            # The two curated mixed-family rules retain their explicit historical orthogroup scope.
            if gate and (node['Network_role']!=gate.split(';',1)[0] or
                         (re.search(r'OG\d+',gate) and re.search(r'OG\d+',gate)[0]!=node['Orthogroup'])):
                calculated[protein,rid]=[]; continue
            context=dict(domains=atlas_hits.get(protein,[]),topology=topologies.get(protein,''),
                         sequence_verified=bool(atlas_hits.get(protein) or protein in topologies),localization=node.get('DeepLoc',''))
            for hit in evaluate_feature(rules[rid],seq,context,policy):
                status=hit['evaluation_status']
                if status=='not_evaluated': continue
                if status=='contradicted': state=CONFLICT
                elif status=='no_qualifying_match': state=ABSENT
                elif hit['detection'] in DETECTED:
                    state=SUPPORTED if status=='supported' and hit['evidence_scope'] in {'predicted_topology','region_context'} else PARTIAL
                    if hit['start'] and hit['detection']=='observed': state=PRESCREEN if status!='supported' else PARTIAL
                else: continue
                observation=dict(state=state,mechanism=rid,source='Current atlas mechanism detector',
                    evidence_scope=hit['evidence_scope'],checks=hit['checks'],reason=hit['evaluation_reason'])
                if hit['start'] and hit['residues']:
                    observation.update(start=hit['start'],end=hit['end'],peptide=hit['residues'])
                records.append(observation)
                for matched in hit.get('matched_domains',[]):
                    records.append(dict(state=PARTIAL,mechanism=rid,source='Current atlas CDD component detector',
                        start=matched['start'],end=matched['end'],model=matched['accession'],evidence_type='saved_domain_component',
                        resolution='COMPONENT_SPECIFIC_MODEL' if matched['hit_type']=='specific' else 'REGIONAL_SEQUENCE_SUPPORT'))
            # Retain new component/sequence evidence for the existing family-specific evaluator.
            catalysis[protein,rid].extend(records)
        calculated[protein,rid]=records

    state_alias={SUPPORTED:'context_supported',PARTIAL:'recovered_component_support',PRESCREEN:'sequence_prescreen',
                 ABSENT:'assessed_pattern_not_recovered',CONFLICT:'context_conflict'}
    for feature in features.values():
        key=(feature['protein_id'],feature['Requirement'])
        if feature.get('evidence_reuse')!='current assessment required' or key not in calculated:
            continue
        observations=calculated[key]
        state,value=resolve(observations)
        # Preserve mixed/unassessed states in the detailed ledger rather than giving them numeric credit.
        feature['feature_state']=state_alias.get(state,state.lower()) if value is not None else 'assessment_pending'
        feature['feature_support_0_1']='' if value is None else str(value)
        feature['Observation']='; '.join(dict.fromkeys(r.get('reason') or r.get('source','') for r in observations))
        feature['Computed_observations']=json.dumps(observations,ensure_ascii=False,sort_keys=True)
    return len(wanted)
