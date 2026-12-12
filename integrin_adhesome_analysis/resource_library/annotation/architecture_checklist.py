"""Create one checklist record per candidate from auditable inputs."""

import hashlib
import json
import re
from collections import Counter, defaultdict
from statistics import median

from architecture_assessment import HIT, sequence_features
from architecture_cdd_resolution import specific_hits
from architecture_family_profiles import DIVERGENT, MATCH, PARTIAL, SUBSTITUTION


TEMPLATE = {
    'name': 'Schisto-Adhesome Atlas Protein Architecture Review',
    'version': '1.0',
    'pdf_sha256': '3010c8bdce1ed827158432710c6c1820d6bd7511c7c3a1550a6b491c32f93f29',
}
CONTEXT_FIELDS = {
    'signal_peptide': ('SignalP.v6.0', 'SignalP_prediction'),
    'transmembrane': ('DeepTMHMM', 'DeepTMHMM_summary'),
    'gpi': ('GPI_anchor', 'GPI_prediction'),
    'coiled_coil': ('Coiled_coil', 'Coiled_coil_prediction'),
    'localization': ('DeepLoc_2.1', 'subcellular_localization'),
    'diagnostic_motifs': ('MotifPrediction_context_supported_count', 'motif_evidence'),
    'phylogeny': ('phylogenetic_support', 'Phylogenetic_support', 'Orthology_GeneTree'),
    'structure': ('structural_evidence',),
    'transcript': ('transcript_evidence',),
    'adhesome_membership': ('adhesome_membership_evidence', 'adhesome_relevance_evidence'),
}
HOUSEKEEPING = {'hsp70_like', 'hsp70', 'generic_kinase_screen', 'generic_atpase'}
REVIEW_CONFLICTS = {'conflict_with_previous_family', 'competing_umbrellas', 'competing_profiles',
                    'conflict_with_existing_assignment', 'competing_reviewed_variants',
                    'cdd_reference_conflict', 'competing_cdd_supported_families'}
STRONG_FAMILY_SCOPES = {'specific_family', 'broad_family'}


def available(row, names):
    for key in names:
        value = row.get(key)
        if value is not None and str(value).strip().casefold() not in {'', 'n/a', 'na', 'none', 'not_tested', 'unavailable'}:
            return str(value).strip()
    return ''


def read_sequence_evidence(paths, rows):
    """Index validation facts for requested IDs, without copying their sequences."""
    requested = {row['protein_id'] for row in rows}
    found = {}

    def record(identifier, pieces):
        sequence = ''.join(pieces).upper()
        terminal_stop = sequence.endswith('*')
        sequence = sequence.removesuffix('*')
        evidence = (hashlib.sha256(sequence.encode()).hexdigest(), len(sequence), terminal_stop,
                    sequence.count('*'), ''.join(sorted(set(sequence) - set('ACDEFGHIKLMNPQRSTVWYBXZJUO*'))))
        if identifier in found and found[identifier] != evidence:
            found[identifier] = None
        else:
            found.setdefault(identifier, evidence)

    for path in paths:
        with path.open(encoding='utf-8-sig') as handle:
            identifier, pieces = '', []
            for line in handle:
                line = line.strip()
                if line.startswith('>'):
                    if identifier in requested:
                        record(identifier, pieces)
                    title = line[1:].split()
                    if not title:
                        raise ValueError(f'Empty FASTA identifier in {path}')
                    identifier, pieces = title[0], []
                elif line and identifier in requested:
                    pieces.append(''.join(line.split()))
                elif line and not identifier:
                    raise ValueError(f'Sequence encountered before a FASTA header in {path}')
            if identifier in requested:
                record(identifier, pieces)
    return found


def unannotated_intervals(domains, length):
    intervals = []
    end = 0
    for domain in sorted(domains, key=lambda hit: (hit[1], hit[2])):
        _, left, right = domain
        if left > end + 1:
            intervals.append([end + 1, left - 1])
        end = max(end, right)
    if end < length:
        intervals.append([end + 1, length])
    return intervals


def sequence_check(row, evidence, ids, provided):
    identifier = row['protein_id']
    if not provided:
        return {'status': 'not_provided'}
    if ids[identifier] > 1:
        return {'status': 'identifier_shared_across_species'}
    if identifier not in evidence:
        return {'status': 'missing_from_fasta'}
    record = evidence[identifier]
    if record is None:
        return {'status': 'conflicting_fasta_records'}
    _, length, terminal, stops, invalid = record
    status = ('invalid_sequence' if not length or invalid or stops else 'length_mismatch'
              if length != row['length'] else 'length_and_residues_checked')
    return {'status': status, 'fasta_length': length, 'terminal_stop_marker': terminal,
            'internal_stop_markers': stops, 'invalid_residues': invalid}


def architecture_checks(row, aliases, prefixes):
    pfam, _, pfam_invalid = sequence_features(row['Pfam_architecture'], '', row['length'], aliases, prefixes)
    cdd, _, cdd_invalid = sequence_features('', row['NCBI_CDD_architecture'], row['length'], aliases, prefixes)
    domains = [(hit[1], int(hit[2]), int(hit[3])) for hit in HIT.finditer(row['consolidated_architecture'])]
    equivalent, other_overlaps = set(), set()
    for a in pfam:
        for b in cdd:
            overlap = min(a.end, b.end) - max(a.start, b.start) + 1
            if 2 * overlap < min(a.end - a.start + 1, b.end - b.start + 1):
                continue
            if a.group == b.group:
                equivalent.add(a.group)
            else:
                other_overlaps.add((a.group, b.group))
    return {'pfam_loci': len(pfam), 'cdd_loci': len(cdd), 'invalid_coordinates': pfam_invalid + cdd_invalid,
            'equivalent_overlapping_models': sorted(equivalent), 'different_overlapping_models': sorted(other_overlaps),
            'ordered_loci': domains, 'model_copy_counts': dict(Counter(name for name, _, _ in domains)),
            'unannotated_intervals': unannotated_intervals(domains, row['length']),
            'reference_status': row.get('reference_architecture_status', 'not_requested'),
            'competing_reference_family': row.get('reference_competing_family', '')}


def placement(row):
    """Use explicit tier context or a family profile bound to an inventory row."""
    declared = available(row, ('adhesome_tier', 'Adhesome_tier', 'atlas_tier'))
    branch = available(row, ('adhesome_branch', 'Adhesome_branch', 'atlas_branch'))
    if declared:
        return declared, branch, 'input_tier'
    stored = (row.get('architecture_reviewed_variant_provenance'), row.get('architecture_profile_provenance'))
    bound = any(json.loads(value).get('inventory_row') is not None for value in stored if value)
    scoped = row.get('architecture_inventory_row_count') == 1
    clean = row.get('architecture_reviewed_variant_status') == 'assigned' or row.get('architecture_profile_status') == 'profile_supported'
    tiers = row.get('architecture_inventory_tiers', '')
    if bound and scoped and clean and tiers:
        return tiers, row.get('architecture_inventory_branches', ''), 'reviewed_family_inventory'
    return '', '', ''


def checklist(rows, sequences, sequence_provided, architecture_rules, cdd_index, canonical):
    aliases = {model: group for group, models in architecture_rules['domain_groups'].items() for model in models}
    ids = Counter(row['protein_id'] for row in rows)
    by_group = defaultdict(list)
    for row in rows:
        if key := row.get('architecture_subgroup'):
            by_group[key].append(row['length'])
    baselines = {group: median(values) for group, values in by_group.items()}
    results = []
    for row in rows:
        seq = sequence_check(row, sequences, ids, sequence_provided)
        domain = architecture_checks(row, aliases, architecture_rules['prefix_groups'])
        structured_cdd = cdd_index.get((row['Specie'], row['protein_id']), ())
        domain['structured_cdd_hit_count'] = len(structured_cdd)
        domain['specific_native_cdd'] = [[hit['accession'], hit['short_name'], hit['start'], hit['end']]
                                         for hit in specific_hits(structured_cdd, row['length'])]
        flags = [part.strip() for part in str(row.get('architecture_review_flags') or '').split(';') if part.strip()]
        if row.get('architecture_profile_provenance') and row['architecture_match'] in {PARTIAL, SUBSTITUTION}:
            evidence = json.loads(row['architecture_profile_provenance'])
            missing = Counter(evidence['expected_core']) - Counter(hit[0] for hit in evidence['matched_locations'])
            flags.extend(f'expected_locus_not_observed:{name}({count})' for name, count in missing.items())
        group = row.get('architecture_subgroup', '')
        baseline = baselines.get(group)
        if baseline and row['length'] < 0.70 * baseline:
            flags.append('shorter_than_subgroup_median')
        if baseline and row['length'] > 1.50 * baseline:
            flags.append('longer_than_subgroup_median')
        context = {kind: available(row, names) for kind, names in CONTEXT_FIELDS.items()}
        match = row['architecture_match']
        scope = row['final_annotation_scope']
        route = row['architecture_audit_decision']
        if ((row.get('architecture_reviewed_variant_route') == 'divergent_library_fallback'
             and row.get('architecture_reviewed_variant_status') == 'assigned')
                or (row.get('architecture_profile_route') == 'divergent_library_fallback'
                    and row.get('architecture_profile_status') == 'profile_supported')):
            route = 'divergent_library_fallback'
        if match == DIVERGENT and row['architecture_context_status'] == 'orthogroup_supported_fusion_domain':
            completeness = 'possible_fusion_or_split'
        else:
            completeness = {MATCH: 'complete', DIVERGENT: 'divergent', PARTIAL: 'partial',
                            SUBSTITUTION: 'partial_with_substitution'}.get(match, 'unresolved')
        statuses = [row.get(key, '') for key in ('architecture_umbrella_status', 'architecture_profile_status',
                                                'architecture_cdd_status', 'architecture_reviewed_variant_status')]
        problems = sorted(REVIEW_CONFLICTS.intersection(statuses))
        if seq['status'] in {'length_mismatch', 'invalid_sequence', 'conflicting_fasta_records'}:
            problems.append(seq['status'])
        if domain['invalid_coordinates']:
            problems.append('invalid_domain_coordinates')
        tier, branch, tier_source = placement(row)
        family = canonical(row['final_audited_family'])
        explicit_exclusion = bool(re.search(r'exclu|negative|reject', row.get('family_decision', ''), re.I))
        tier_key = tier.casefold()
        explicit_exclusion |= tier_key in {'exclude', 'excluded'}
        core_tier = 'core adhesome' in tier_key or tier_key == 'direct/core'
        branch_tier = any(term in tier_key for term in ('actin', 'structural', 'regulatory', 'specialized',
                                                       'extracellular remodeler', 'meta/branch'))
        adhesion_context = core_tier or branch_tier or bool(context['adhesome_membership'])
        if explicit_exclusion or (family in HOUSEKEEPING and not adhesion_context):
            relevance = 'exclude'
        elif core_tier or branch_tier:
            relevance = 'core_candidate' if core_tier else 'branch_candidate'
        else:
            relevance = 'provisional' if family else 'unresolved'
        high_family = bool(family and scope in STRONG_FAMILY_SCOPES and row['final_assignment_role'] == 'adhesome_family')
        family_confidence = ('low' if problems and family else 'high' if high_family else 'moderate'
                             if family and completeness in {'complete', 'divergent'} else 'low' if family else 'unresolved')
        subtype_confidence = ('moderate' if row.get('architecture_subfamily') and not problems else 'unresolved')
        decision = ('exclude' if relevance == 'exclude' else 'review' if problems or not family else 'accept'
                    if high_family and relevance in {'core_candidate', 'branch_candidate'}
                    and completeness in {'complete', 'divergent'} else 'provisional')
        validation = [*problems]
        if seq['status'] in {'missing_from_fasta', 'identifier_shared_across_species'}:
            validation.append(seq['status'])
        if completeness.startswith('partial') or completeness == 'possible_fusion_or_split':
            validation.append('review_model_boundaries_and_missing_features')
        if row.get('architecture_subfamily_status') in {'single_locus_diagnostic', 'competing_subfamilies'}:
            validation.append('seek_independent_subfamily_evidence')
        if not topology_available(context):
            validation.append('topology_context_unavailable')
        if not tier:
            validation.append('adhesome_placement_unresolved')
        results.append({
            'Specie': row['Specie'], 'protein_id': row['protein_id'], 'Orthology_Orthogroup': row['Orthology_Orthogroup'],
            'length': row['length'], 'reviewer': 'automated_architecture_review', 'revised_family': row['final_audited_family'],
            'revised_protein_name': row['final_protein_name'], 'consolidated_architecture': row['consolidated_architecture'],
            'completeness': completeness, 'family_confidence': family_confidence, 'subfamily_confidence': subtype_confidence,
            'adhesome_relevance': relevance, 'adhesome_tier_context': tier, 'adhesome_branch_context': branch,
            'decision': decision, 'assignment_route': route, 'missing_or_unusual_features': ';'.join(dict.fromkeys(flags)),
            'orthogroup_subgroup': group, 'validation_needed': ';'.join(dict.fromkeys(validation)),
            'checklist_evidence': json.dumps({'sequence': seq, 'domain_reconciliation': domain,
                                             'context': context, 'subgroup_median_length': baseline,
                                             'orthogroup_comparison': row.get('architecture_state', ''),
                                             'tier_source': tier_source,
                                             'naming_rationale': row.get('architecture_naming_basis', '')},
                                            ensure_ascii=True, separators=(',', ':'))
        })
    return results


def topology_available(context):
    return any(context[key] for key in ('signal_peptide', 'transmembrane', 'gpi', 'localization'))
