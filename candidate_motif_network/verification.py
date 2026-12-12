"""Independent checks of exported sequence/coordinate and network invariants."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from io_utils import fasta, table


def verify(out, baseline=None):
    out=Path(out)
    mapping=json.loads((out/'prepared.json').read_text())['mapping']
    seq=dict(fasta(out/'candidates.faa'))
    observations=json.loads((out/'observations.json').read_text())
    contexts=json.loads((out/'context.json').read_text())
    with (out/'cytoscape_edges.tsv').open(encoding='utf-8',newline='') as f:
        edges=list(csv.DictReader(f,delimiter='\t'))
    with (out/'cytoscape_nodes.tsv').open(encoding='utf-8',newline='') as f:
        nodes=list(csv.DictReader(f,delimiter='\t'))
    ids={r['protein_id'] for r in nodes}
    wanted=set(seq); source_matches=defaultdict(set)
    for source in sorted({p for m in mapping for p in m['source_fasta'].split(';') if p}):
        for ident,sequence in fasta(source):
            if ident in wanted:source_matches[ident].add(sequence)
    checks={
        'all_exported_sequences_equal_original_sources':all(source_matches[i]=={s} for i,s in seq.items()),
        'all_resolved_candidates_exported':set(seq)=={m['protein_id'] for m in mapping if m['status']=='resolved'},
        'all_occurrence_coordinates_and_residues_match':all(
            seq[r['protein_id']][r['start']-1:r['end']]==r['residues']
            for r in observations if r.get('start')),
        'all_domain_coordinates_in_sequence_bounds':all(
            1<=d['start']<=d['end']<=len(seq[i]) for i,c in contexts.items() for d in c['domains']),
        'failed_context_not_promoted':all(r['confidence']=='Unsupported' for r in observations if r.get('context_status')=='contradicted'),
        'edge_contradictions_not_promoted':all(r['confidence']=='Unsupported' for r in edges if 'fail' in json.loads(r['checks']).values()),
        'all_edge_endpoints_in_atlas_mapping':all(r[k] in ids for r in edges for k in ('source','target')),
        'nonprotein_nodes_have_no_protein_sequence_or_score':all(r['protein_id'] not in seq and not r.get('observed_component_score')
            for r in nodes if r.get('node_type') not in ('protein',None)),
        'edge_evidence_scope_explicit':all(r['interpretation']=='deterministic_sequence_context_evidence' for r in edges),
        'successful_topology_exported_as_support':all(r['detection']=='topology_support' for r in observations if r['checks'].get('single_tm_cytoplasmic_tail')=='pass'),
        'evaluated_no_match_not_labelled_unevaluated':all(r['confidence']=='No qualifying match' for r in observations if r.get('evaluation_status')=='no_qualifying_match'),
        'output_schema_policy_compliant':all('experiment' not in k for r in observations+edges for k in r),
    }
    evolution_path=out/'evolutionary_observations.json'
    if evolution_path.is_file():
        evolution=json.loads(evolution_path.read_text())
        checks.update(
            evolutionary_coordinates_match=all(seq[r['protein_id']][r['start_aa']-1:r['end_aa']]==r['matched_sequence']
                for r in evolution if r['start_aa']),
            evolutionary_alias_coordinates_match=all(seq[r['protein_id']][h['start']-1:h['end']]==h['residues']
                for r in evolution for h in r['regex_hits']),
            evolutionary_scores_unchanged=all(r['score_application']=='none_additive_review' for r in evolution),
            evolutionary_support_requires_alignment=all(any(s['status']=='ALIGNED_PATTERN_SUPPORT' and s['anchors'] and
                len(s['matched_species'])>=2 for s in r['alignment_support']) for r in evolution
                if r['motif_conservation_status']=='ALIGNED_PATTERN_SUPPORT'),
            evolutionary_eligibility_requires_all_context=all(all(v=='pass' for v in r['context_checks'].values()) and
                r['motif_conservation_status']=='ALIGNED_PATTERN_SUPPORT' and not r['exploratory_metal_site_variant']
                for r in evolution if r['scoring_eligible']),
            alignment_rescues_are_traceable_proposals=all(not proposal['scoring_eligible'] and proposal['anchor']['source'] and
                proposal['pattern_bearing_members'] and seq[r['protein_id']][proposal['start_aa']-1:proposal['end_aa']]==proposal['residues']
                for r in evolution for proposal in r['alignment_rescue_proposals']))
    scoring_qc_path=out/'scan_qc.json'
    if scoring_qc_path.is_file():
        scoring=json.loads((out/'evolutionary_scores.json').read_text())
        blueprint=json.loads(scoring_qc_path.read_text())['scoring_version']=='motif-evo-2.0'
        hits_by_unit=defaultdict(list)
        for hit in scoring['hits']:hits_by_unit[hit['evidence_unit']].append(hit)
        with (out/'edge_variant_evidence.tsv').open(encoding='utf-8',newline='') as f:
            scored_edges=list(csv.DictReader(f,delimiter='\t'))
        checks.update(
            evolutionary_score_bounds_and_context=all(0<=(h['network_score'] or 0)<=h['deterministic_variant_score']<=1 and
                (h['network_eligible'] or h['network_score']==(None if blueprint else 0)) and
                (h['decision']!='CONTEXT_CONFLICT' or not h['network_eligible']) for h in scoring['hits']),
            evolutionary_alternatives_keep_sequence_and_provenance=all(
                seq[h['protein_id']][h['start_aa']-1:h['end_aa']]==h['matched_sequence'] and h['provenance']['alternative_site'] and
                (h['match_class']!='ALIGNMENT_SIMILARITY_CANDIDATE' or not h['network_eligible'])
                for h in scoring['hits'] if not h.get('regex_observed',True)),
            evolutionary_feature_scores_are_maxima=len(scoring['features'])==len({x['evidence_unit'] for x in scoring['features']}) and
                all(f['feature_score']==max((h['deterministic_variant_score'] for h in hits_by_unit[f['evidence_unit']]),default=None)
                    and f['network_score']==(None if f.get('external_rule_status')=='CONFLICT' and blueprint else
                        max((h['network_score'] for h in hits_by_unit[f['evidence_unit']]
                             if h['network_score'] is not None),default=None))
                    for f in scoring['features']),
            evolutionary_edge_claims_match_canonical={r['edge_id']:r['Claim_status'] for r in scored_edges}==
                {r['edge_id']:r['Claim_status'] for r in edges},
            evolutionary_edge_scores_require_two_supported_sides=all(
                {x['side'] for x in json.loads(r['interface_evidence']) if x['status']=='SUPPORTED'}=={'A','B'} and
                all(x['status']=='SUPPORTED' for x in json.loads(r['interface_evidence'])) and
                bool(json.loads(r['variant_evidence_units'])) for r in scored_edges if r['deterministic_interface_score']))
        if blueprint:
            checks['blueprint_pair_resolution_requires_review_without_score_changes']=all(
                not r['deterministic_interface_score'] and
                (r['evidence_readiness']!='PAIR_CONTEXT_SUPPORTED' or
                 r['pair_context_status']=='SUPPORTED' and json.loads(r['pair_context_evidence']).get('evidence_reference'))
                for r in scored_edges)
    if not all(checks.values()):raise ValueError('Export verification failed: '+str([k for k,v in checks.items() if not v]))
    templates=defaultdict(list)
    for edge in edges:templates[edge['template']].append(edge)
    examples=[]
    for template,rows in sorted(templates.items()):
        examples.append(dict(template=template,mechanism=rows[0]['mechanism'],pairs=len(rows),
            confidence_counts=dict(Counter(r['confidence'] for r in rows)),
            evaluation_counts=dict(Counter(r['evaluation_status'] for r in rows)),
            endpoints_with_sequences=sum(r['source'] in seq and r['target'] in seq for r in rows),
            both_endpoint_screens_supported=sum(json.loads(r['checks'])['both_endpoint_feature_screens']=='pass' for r in rows)))
    table(out/'interaction_template_review.tsv',examples,
          ['template','mechanism','pairs','confidence_counts','evaluation_counts','endpoints_with_sequences','both_endpoint_screens_supported'])
    report={'checks':checks,'verified_sequence_count':len(seq),'reviewed_pair_count':len(edges),
            'templates':examples,'scope':'Computational sequence, domain, topology and pair-evidence checks'}
    summary=json.loads((out/'execution_summary.json').read_text())
    lines=['# Candidate motif evidence execution report','',
        f"Recovered {len(seq)} of {summary['atlas_candidates']} atlas candidates; assessed {len(edges)} proposed pairs.",
        f"Evaluated {summary['candidate_rule_evaluations']} candidate/rule combinations and observed {summary['motif_occurrences']} literal sequence-pattern occurrences.",
        f"{summary['failed_context_occurrences']} observations failed context checks; none was promoted.",
        f"Edge confidence counts: {summary['edge_confidence']}.",
        f"Automated evidence screens: {summary['rules_with_automated_screen']} of {summary['atlas_rules']} atlas rules. Topology-supported feature rows: {summary['topology_supported']}.",
        f"Feature evaluation statuses: {summary['feature_evaluation_status']}.",
        f"All {len(checks)} export consistency checks passed; all source sequences were reread for comparison.",
        '', '## Representative interactions', '', '| Template | Mechanism | Pairs | Confidence |', '| --- | --- | ---: | --- |']
    for r in examples:
        if r['template'] in ('ET002','ET003','ET004','ET007','ET008','ET012'):
            lines.append(f"| {r['template']} | {r['mechanism']} | {r['pairs']} | {r['confidence_counts']} |")
    if 'evolutionary' in summary:
        evo=summary['evolutionary'];report['evolutionary']=evo
        lines+=['','## Evolutionary context','',
            f"Library: {evo['patterns']} patterns across {evo['parent_rules']} existing rules. Matched loci: {evo['unique_loci']}; raw aliases: {evo['raw_pattern_hits']}.",
            f"Sequence/context statuses: {evo['status_counts']}. Alignment statuses: {evo['conservation_counts']}.",
            f"Divergent aligned-site review proposals: {evo['alignment_rescue_proposals']}. Context/alignment-eligible loci: {evo['scoring_eligible_loci']}.",
            'Evolutionary evidence is additive review evidence. Canonical node/edge scores and protein identities are unchanged.',
            'Missing alignments are not evaluated. Pattern agreement in a supplied subgroup is not evidence of ancestral state, duplication timing or physical binding.',
            'See families/*/evolutionary_motifs.tsv for positions, aliases, subgroup evidence and provenance.']
    if summary.get('evolutionary_scoring'):
        overlay=summary['evolutionary_scoring'];report['evolutionary_scoring']=overlay
        report['atlas_claim_declaration']=summary['atlas_claim_declaration']
        lines+=['','## Deterministic variant scores','',
            f"{overlay['eligible_feature_units']} of {overlay['feature_evidence_units']} protein/rule units passed the motif context gates.",
            (f"{overlay['edge_pair_context_supported']} pairs have explicit pair review and supported endpoint requirements."
             if overlay['scoring_version']=='motif-evo-2.0' else
             f"{overlay['edge_complete_context_support']} proposed pairs have complete endpoint support that includes a motif variant."),
            f"Atlas claim labels: {overlay['claim_status_counts']}.",
            summary['atlas_claim_declaration']]
    if baseline:
        baseline=Path(baseline)
        if dict(fasta(baseline/'candidates.faa'))!=seq:raise ValueError('Comparison requires the same candidate sequences')
        with (baseline/'cytoscape_edges.tsv').open(encoding='utf-8',newline='') as f:
            old={r['edge_id']:r for r in csv.DictReader(f,delimiter='\t')}
        if set(old)!={r['edge_id'] for r in edges}:raise ValueError('Comparison requires the same pair cohort')
        transitions=[]
        for edge in edges:
            previous=old[edge['edge_id']]
            if (previous['source'],previous['target'])!=(edge['source'],edge['target']):raise ValueError('Comparison endpoint mismatch')
            transitions.append(dict(edge_id=edge['edge_id'],source=edge['source'],target=edge['target'],template=edge['template'],
                previous_confidence=previous['confidence'],current_confidence=edge['confidence'],evaluation_status=edge['evaluation_status'],
                evaluated_rules=edge['evaluated_rule_count'],unevaluated_rules=edge['unevaluated_rule_count']))
        table(out/'comparison_to_previous.tsv',transitions,list(transitions[0]) if transitions else ['edge_id'])
        changed=Counter(r['current_confidence'] for r in transitions if r['previous_confidence']=='Not evaluated')
        report['previous_not_evaluated_transitions']=dict(changed)
        lines+=['','## Same-cohort comparison','',f"Previously Not evaluated pairs now classify as: {dict(changed)}.",
                'See comparison_to_previous.tsv for every pair and its evaluated/unevaluated rule counts.']
    lines+=['','## Interpretation and outstanding evidence','',*['- '+x for x in summary['limitations']],
            '- Exact topology sequence matching supports identifier reconciliation; it does not independently verify the input sequence used for every CDD/DeepLoc/SignalP prediction.',
            '- A complete literal motif scan can establish absence of that exact pattern, but cannot exclude functional variants.',
            '- Confidence scores are evaluated-component fractions, not probabilities. Read the evaluated fraction and individual checks alongside every score.',
            '- Unevaluated means an evaluator or required input is unavailable. No qualifying match means an implemented screen ran without a passing match. Partial support identifies observed evidence with outstanding requirements.',
            '- Scaffold-context matches support the protein region or architecture; they are not labelled as resolved binding sites.']
    (out/'validation_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    (out/'execution_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    return report
