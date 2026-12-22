"""Evaluate only measurable atlas requirements; expose pending requirements."""
import re

from atlas_context import confidence, intervals, validate
from atlas_domain_evidence import eligible, screen

SUPPORTED={'observed','domain_screen_support','topology_support','region_support','partial_domain_support'}


def evaluate_feature(rule, sequence, ctx, policy):
    rid=rule['rule_id']; settings=policy.get('rules',{}).get(rid,{})
    regex=settings.get('regex',rule.get('regex_prescreen','')); topology=ctx.get('topology','')
    repeats=settings.get('required_distinct_ordered_lIM_domains')
    if repeats:
        settings=dict(settings,domains=[settings['domains'][0]]*repeats)
    dom=screen(ctx,settings,policy); domains=eligible(ctx,policy)
    tm=intervals(topology,'M')
    single_tail=bool(len(tm)==1 and tm[0][1]<len(sequence) and set(topology[tm[0][1]:])=={'I'})
    method='regex_prescreen' if regex else 'CDD_domain_screen' if dom['patterns'] else 'not_implemented'
    positions=[]; reason=''; region_context=False
    if regex:
        positions=[(m.start(1)+1,m.end(1),m.group(1)) for m in re.finditer('(?=('+regex+'))',sequence)]
        if any(a>b for a,b,s in positions):raise ValueError('Empty motif regex: '+rid)
    custom=settings.get('evaluator')
    if rule['feature_type']=='TOPOLOGY':
        method='topology';reason='topology_missing' if not topology else ''
    elif custom=='cytoplasmic_tail':
        method='topology_region';region_context=True
        if single_tail:positions=[(tm[0][1]+1,len(sequence),sequence[tm[0][1]:])]
        else:reason='tail_context_unavailable' if not topology else 'single_cytoplasmic_tail_not_found'
    elif custom=='intermotif_st':
        method='tail_interval_residue_scan';region_context=True
        if single_tail:
            proximal=list(re.finditer('NP.[YF]',sequence))
            proximal=[m for m in proximal if m.start()>=tm[0][1]]
            if proximal:
                prox=proximal[0]; distal=re.search('N..[YF]',sequence[prox.end():])
                if distal:
                    a,b=prox.end()+1,prox.end()+distal.start()
                    positions=[(m.start()+a,m.start()+a,m.group()) for m in re.finditer('[ST]',sequence[a-1:b])]
                    reason='no_ST_in_defined_interval' if not positions else ''
                else:reason='distal_anchor_unavailable'
            else:reason='proximal_anchor_unavailable'
        else:reason='tail_context_unavailable'
    if not positions:positions=[(0,0,'')]
    result=[]
    for a,b,residues in positions:
        checks=validate(rule,sequence,topology,a,b,domains)
        checks.pop('atlas_validation_requirements',None)
        pending=list(settings.get('pending_requirements',['atlas_alignment_or_interface_requirements']))
        checks.update({'sequence_present':'pass'})
        if dom['patterns']:
            checks['domain_architecture_screen']='pass' if dom['chain'] else 'unknown'
            if dom['chain']:
                checks['domain_model_alignment_complete']='pass' if all(d['incomplete']=='-' for d in dom['chain']) else 'unknown'
        if regex:checks['literal_pattern']='pass' if a else 'unknown'
        if a and settings.get('inside_domain'):
            checks['inside_diagnostic_domain']=('pass' if any(d['start']<=a<=b<=d['end'] for d in dom['matched']) else
                                               'fail' if dom['matched'] else 'unknown')
        if a and settings.get('before_domains'):
            boundary=screen(ctx,{'domains':settings['before_domains']},policy)
            checks['before_domain_region']='pass' if boundary['chain'] and b<boundary['chain'][0]['start'] else 'fail' if boundary['chain'] else 'unknown'
        if rid=='ITGB_NPXY_PROX' and a:
            earlier=[m for m in re.finditer('NP.[YF]',sequence[:a-1]) if topology and set(topology[m.start():m.end()])=={'I'}]
            if earlier:checks['proximal_order']='fail'
        if a and ctx.get('signalp') and ctx['signalp'].get('cleavage_after') and ctx.get('sequence_verified'):
            checks['after_signal_cleavage']='pass' if a>ctx['signalp']['cleavage_after'] else 'fail'
        # Whole-protein localization is supporting context, not residue accessibility.
        localization={s.strip().lower() for s in re.split(r'[,;]',ctx.get('localization','')) if s.strip()}
        region=rule['sequence_region'].lower()
        if a and localization:
            if 'extracellular' in region:checks['predicted_compartment_support']='pass' if 'extracellular' in localization else 'unknown'
            elif any(x in region for x in ('cytoplasm','cytosol','intracellular')):
                checks['predicted_compartment_support']='pass' if 'cytoplasm' in localization else 'unknown'
        if rule['feature_type']=='TOPOLOGY':
            checks['single_tm_cytoplasmic_tail']='pass' if single_tail else 'fail' if topology else 'unknown'
            detection='topology_support' if single_tail else 'no_qualifying_match' if topology else 'not_evaluated'
        elif custom:
            detection='region_support' if a else 'no_qualifying_match' if reason in ('no_ST_in_defined_interval','single_cytoplasmic_tail_not_found') else 'not_evaluated'
        elif regex:
            detection='observed' if a else 'no_qualifying_match'
            reason=reason or ('literal_pattern_absent' if not a else '')
        elif dom['patterns']:
            detection={'supported':'domain_screen_support','partial_support':'partial_domain_support',
                       'no_qualifying_match':'no_qualifying_match','not_evaluated':'not_evaluated'}[dom['status']]
            reason='CDD_input_missing_or_unverified' if dom['status']=='not_evaluated' else 'no_matching_CDD_profile_at_cutoff' if dom['status']=='no_qualifying_match' else 'incomplete_domain_combination' if dom['status']=='partial_support' else ''
        else:
            detection='not_evaluated';reason=settings.get('unavailable_reason','requires_alignment_structure_or_regulatory_state')
        scope=settings.get('support_scope','domain_architecture' if dom['patterns'] and not regex else 'sequence_pattern')
        if region_context:scope='region_context'
        if rule['feature_type']=='TOPOLOGY':scope='predicted_topology'
        if pending and detection in SUPPORTED:checks['remaining_rule_requirements']='unknown'
        contradicted='fail' in checks.values()
        status=('contradicted' if contradicted else 'partial_support' if detection in SUPPORTED and
                (pending or detection=='partial_domain_support') else 'supported' if detection in SUPPORTED else detection)
        tier,score,coverage=confidence(checks,policy.get('component_weights'))
        if status=='no_qualifying_match':tier='No qualifying match'
        if status=='not_evaluated':tier='Not evaluated'
        result.append(dict(rule_id=rid,feature=rule['expected_feature'],evidence_class=rule['feature_type'],
            detection_method=method,occurrence_count=sum(bool(s) for x,y,s in positions),
            start=a or '',end=b or '',residues=residues,detection=detection,evaluation_status=status,
            evaluation_reason=reason,evidence_scope=scope,
            context_status='contradicted' if contradicted else 'partially_compatible' if detection in SUPPORTED else status,
            confidence=tier,observed_component_score=score,evaluated_fraction=coverage,checks=checks,
            matched_domains=dom['matched'],selected_architecture=dom['chain'] or [],domain_locus_counts=dom['counts'],
            cdd_evidence_tiers=dom['tiers'],domain_screen_status=dom['status'],
            model_coverage_status='not_provided_by_hit_table',pending_requirements=pending,
            required_context=rule['required_context'],validation_method=rule['validation_method'],
            acceptance_rule=rule['acceptance_rule'],literature=rule['source_url']))
    return result
