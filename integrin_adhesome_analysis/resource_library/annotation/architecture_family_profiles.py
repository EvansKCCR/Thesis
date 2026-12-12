"""Report architecture matches against reviewed family profiles and public references."""

from collections import defaultdict
import json
import re

from architecture_assessment import HIT
from architecture_inventory import ordered_locations, read_inventory


MATCH = 'exact match'
DIVERGENT = 'exact but divergent'
PARTIAL = 'partial'
SUBSTITUTION = 'partial with extra feature substitution'
NO_MATCH = 'not match'


def row_locations(row, aliases):
    locations = set()
    for field in ('consolidated_architecture', 'Pfam_architecture', 'NCBI_CDD_architecture'):
        for hit in HIT.finditer(row[field]):
            name, start, end = hit[1].strip(), int(hit[2]), int(hit[3])
            if 1 <= start <= end <= row['length']:
                locations.add((aliases.get(name, name), start, end))
    return sorted(locations, key=lambda hit: (hit[1], hit[2], hit[0]))


def nonoverlapping_extra(hit, core):
    _, start, end = hit
    return all(end < left or start > right for _, left, right in core)


def profile_evidence(row, profile, aliases):
    hits = row_locations(row, aliases)
    core_patterns = (profile['core'], *profile.get('alternative_cores', ()))
    core = next((match for pattern in core_patterns if (match := ordered_locations(hits, pattern))), [])
    expected_models = {name for pattern in core_patterns for name in pattern}.union(profile.get('optional', ()))
    observed = core or ordered_locations(hits, profile.get('substitution', ()))
    replacement = not core and bool(observed)
    anchor = ordered_locations(hits, profile['anchor'])
    minimum = profile.get('partial_min_model_fraction', 0)
    if minimum:
        anchor = [hit for hit in anchor if (hit[2] - hit[1] + 1) / row['length'] >= minimum]
        if len(profile['core']) == 1 and not anchor:
            return None
    promotable = bool(observed or anchor)
    if not observed:
        observed = anchor or ordered_locations(hits, profile.get('partial_context', ()))
        if not observed:
            return None
        promotable = promotable or profile.get('allow_partial_context_candidate', False)
    extra = [hit for hit in row_locations(
        dict(row, Pfam_architecture='', NCBI_CDD_architecture=''), aliases)
             if hit[0] not in expected_models
             and nonoverlapping_extra(hit, observed)]
    category = (SUBSTITUTION if replacement else PARTIAL if not core else
                DIVERGENT if extra or profile.get('complete_divergent') else MATCH)
    return category, observed, extra, promotable


def cdd_profile_evidence(profile, records, reference_profiles, length, architecture_locations=()):
    """Return complete, family-linked CDD support without using CDD alone.

    The candidate motif-network table contributes only a small reference set of
    native CDD model names that were specific and sequence-verified in multiple
    source proteins. A candidate still needs a matching ordered architecture
    profile before this evidence can support or resolve an assignment.
    """
    reference_id = profile.get('cdd_reference_id', '')
    reference = reference_profiles.get(reference_id)
    if not reference:
        return {'status': 'not_configured', 'reference_id': reference_id, 'matched_models': [],
                'minimum_models': 0, 'source_supporting_sequences': 0}
    if not records:
        return {'status': 'not_evaluated_no_structured_hits', 'reference_id': reference_id,
                'matched_models': [], 'minimum_models': reference['minimum_distinct_models_for_support'],
                'source_supporting_sequences': reference['source_supporting_sequences']}
    from architecture_cdd_resolution import specific_hits

    observed = specific_hits(records, length)
    expected = {(item['model'].casefold(), item['accession'].casefold()): item
                for item in reference['specific_native_cdd_models']}
    matched = {}
    for hit in observed:
        key = str(hit['short_name']).casefold(), str(hit['accession']).casefold()
        overlaps_core = any(
            hit['start'] <= right and hit['end'] >= left
            for _, left, right in architecture_locations)
        if key in expected and overlaps_core:
            matched[key] = {'model': expected[key]['model'], 'accession': expected[key]['accession'],
                            'start': hit['start'], 'end': hit['end']}
    minimum = int(reference['minimum_distinct_models_for_support'])
    distinct_loci = {(item['start'], item['end']) for item in matched.values()}
    status = ('specific_reference_support' if len(matched) >= minimum and len(distinct_loci) >= minimum else
              'partial_specific_reference_support' if matched else 'no_reference_model_match')
    return {'status': status, 'reference_id': reference_id, 'matched_models': list(matched.values()),
            'minimum_models': minimum,
            'source_supporting_sequences': reference['source_supporting_sequences'],
            'source_family_label': reference['source_family_label'],
            'source_examples': reference['source_example_protein_ids']}


def reference_match(row):
    if row.get('invalid_domain_coordinates') or re.search(r'exclu|negative|reject', row.get('family_decision', ''), re.I):
        return NO_MATCH, 'excluded or invalid observed coordinates'
    scope = row['final_annotation_scope']
    context = row['architecture_context_status']
    if context == 'reviewed_inventory_variant':
        provenance = json.loads(row['architecture_reviewed_variant_provenance'])
        return (DIVERGENT if provenance['extra_features'] else MATCH), provenance['rule']
    if context in {'orthogroup_divergent_family_candidate', 'orthogroup_supported_fusion_domain'}:
        return DIVERGENT, 'complete ordered orthogroup family core with a separate extra domain'
    if scope in {'fragment_candidate', 'region_only'}:
        return PARTIAL, 'supported family region or fragment'
    evidence = json.loads(row.get('reference_architecture_evidence') or '{}')
    matches = [source for source in evidence.values() if source['ordered_matches']]
    reference_status = row.get('reference_architecture_status', '')
    if reference_status == 'reference_supported':
        if any(e['reference_coverage'] == 1 and e['query_coverage'] == 1 for e in matches):
            return MATCH, 'complete observed and reference domain order'
        if any(e['reference_coverage'] == 1 for e in matches):
            return DIVERGENT, 'complete reference domain order with additional observed domains'
    if (row['architecture_pfam_status'] == 'unique_complete_literature_supported_pfam_architecture'
            and scope == 'specific_family'):
        return MATCH, 'complete literature-linked Pfam family core'
    if matches or scope in {'specific_family', 'broad_family', 'domain_only'}:
        return PARTIAL, 'shared or incomplete architecture evidence'
    if row.get('architecture_rule_status') in {'architecture_supported', 'family_affinity_only', 'competing_family_rules'}:
        return PARTIAL, 'observed architecture-rule proposal requiring final resolution'
    return NO_MATCH, 'no qualifying observed architecture'


def annotate_family_profiles(rows, inventory_path, config, canonical, cdd_index=None, cdd_reference_config=None):
    if config.get('schema_version') != '1.0':
        raise ValueError('Architecture family profiles require schema version 1.0')
    if cdd_reference_config and cdd_reference_config.get('schema_version') != '1.0':
        raise ValueError('CDD architecture reference profiles require schema version 1.0')
    records, _ = read_inventory(inventory_path)
    indexed = {(r['Orthogroup'], r['Role']): r['_source_row'] for r in records}
    profiles = defaultdict(list)
    portable_ids = set(config.get('portable_profiles', ()))
    if portable_ids - {profile['id'] for profile in config['profiles']}:
        raise ValueError('Unknown portable architecture profile')
    portable = [profile for profile in config['profiles'] if profile['id'] in portable_ids]
    cdd_index = cdd_index or {}
    cdd_reference_config = cdd_reference_config or {}
    cdd_reference_profiles = cdd_reference_config.get('profiles', {})
    for profile in config['profiles']:
        roles = profile.get('inventory_roles') or [profile['inventory_role']]
        for group in profile['groups']:
            inventory_row = next((indexed[group, role] for role in roles if (group, role) in indexed), None)
            if inventory_row:
                profiles[group].append((profile, inventory_row))

    for row in rows:
        row['architecture_match'], row['architecture_match_basis'] = reference_match(row)
        row['architecture_profile_status'] = 'no_reviewed_profile'
        row['architecture_profile_confidence_label'] = ''
        row['architecture_profile_route'] = ''
        row['architecture_profile_provenance'] = ''
        row['architecture_profile_cdd_status'] = 'not_evaluated_no_matching_profile'
        row['architecture_profile_cdd_models'] = ''
        row['architecture_profile_cdd_reference'] = ''
        row['architecture_profile_cdd_resolution'] = 'not_used'
        if row['architecture_match_basis'] == 'excluded or invalid observed coordinates':
            continue
        candidates = profiles.get(row['Orthology_Orthogroup'], ())
        matched = [(profile, inventory_row, evidence) for profile, inventory_row in candidates
                   if (evidence := profile_evidence(row, profile, config['model_aliases']))]
        # Portable family profiles are evaluated independently of orthogroup
        # membership and prior Stage 2 scope. A unique supported profile may
        # therefore promote or correct a family call on its own.
        route = 'inventory_linked' if candidates else 'independent_profile'
        matched_ids = {profile['id'] for profile, _, _ in matched}
        matched.extend((profile, None, evidence) for profile in portable
                       if profile['id'] not in matched_ids
                       and (evidence := profile_evidence(row, profile, config['model_aliases']))
                       and evidence[0] in {MATCH, DIVERGENT, SUBSTITUTION}
                       and len(evidence[1]) >= 2)
        if any(inventory_row is None for _, inventory_row, _ in matched):
            route = 'independent_profile'
        cdd_evidence = {}
        for profile, _, profile_evidence_result in matched:
            if not profile_evidence_result:
                continue
            cdd_evidence[profile['id']] = cdd_profile_evidence(
                profile, cdd_index.get((row['Specie'], row['protein_id']), ()),
                cdd_reference_profiles, row['length'], profile_evidence_result[1])
        # A validated, profile-specific CDD signature may resolve competing
        # architecture matches only when every competitor has a configured CDD
        # reference. Missing CDD coverage therefore cannot be treated as evidence
        # against a competing family.
        cdd_tie_break = False
        if len(matched) > 1 and all(profile.get('cdd_reference_id') in cdd_reference_profiles
                                    for profile, _, _ in matched):
            supported = [(profile, inventory_row, evidence) for profile, inventory_row, evidence in matched
                         if cdd_evidence[profile['id']]['status'] == 'specific_reference_support']
            if len(supported) == 1:
                matched = supported
                cdd_tie_break = True
        if len(matched) != 1:
            if candidates or matched:
                row['architecture_profile_status'] = 'competing_profiles' if matched else 'no_profile_match'
            if cdd_evidence:
                statuses = [item['status'] for item in cdd_evidence.values()]
                row['architecture_profile_cdd_status'] = ('specific_reference_support' if 'specific_reference_support' in statuses
                    else 'partial_specific_reference_support' if 'partial_specific_reference_support' in statuses
                    else ';'.join(sorted(set(statuses))))
                row['architecture_profile_cdd_models'] = ';'.join(sorted({
                    item['model'] for evidence in cdd_evidence.values() for item in evidence['matched_models']}))
                row['architecture_profile_cdd_reference'] = ';'.join(sorted({
                    evidence['reference_id'] for evidence in cdd_evidence.values() if evidence['reference_id']}))
            continue
        profile, inventory_row, (category, observed, extra, promotable) = matched[0]
        profile_cdd = cdd_evidence.get(profile['id'])
        if profile_cdd is None:
            profile_cdd = cdd_profile_evidence(
                profile, cdd_index.get((row['Specie'], row['protein_id']), ()),
                cdd_reference_profiles, row['length'], observed)
        family = profile['family']
        previous = row['final_audited_family']
        compatible = {canonical(value) for value in (family, *profile.get('compatible_prior', ()))}
        replaceable = {canonical(value) for value in profile.get('replace_prior', ())} if category == SUBSTITUTION else set()
        row['architecture_profile_route'] = route
        row['architecture_match'] = category
        row['architecture_match_basis'] = profile['id']
        row['architecture_profile_cdd_status'] = profile_cdd['status']
        row['architecture_profile_cdd_models'] = ';'.join(sorted({item['model'] for item in profile_cdd['matched_models']}))
        row['architecture_profile_cdd_reference'] = profile_cdd['reference_id']
        row['architecture_profile_cdd_resolution'] = 'unique_profile_competition_resolved' if cdd_tie_break else 'support_only'
        row['architecture_profile_provenance'] = json.dumps({
            'profile': profile['id'], 'route': route, 'inventory_row': inventory_row,
            'inventory_orthogroup': row['Orthology_Orthogroup'] if inventory_row is not None else '',
            'reference_source': config['source'], 'reference_example_proteins': profile['examples'],
            'expected_core': profile['core'], 'matched_locations': observed, 'extra_locations': extra,
            'cdd_reference_support': profile_cdd,
            'replacement_pattern': profile.get('substitution', []) if category == SUBSTITUTION else [],
            'previous_family': previous, 'previous_decision': row['architecture_audit_decision'],
        }, ensure_ascii=True, separators=(',', ':'))
        if not promotable:
            row['architecture_profile_status'] = 'partial_context_only'
            row['architecture_profile_confidence_label'] = 'Low'
            continue
        row['architecture_profile_status'] = 'profile_supported'
        confidence_policy = config.get('confidence_policy', {})
        if profile_cdd['status'] == 'specific_reference_support' and category == MATCH:
            confidence = confidence_policy.get('specific_cdd_complete', 'Very high')
        elif category == MATCH:
            confidence = confidence_policy.get('complete_profile', 'High')
        elif category in {DIVERGENT, SUBSTITUTION}:
            confidence = confidence_policy.get('complete_divergent_profile', 'Moderate')
        else:
            confidence = confidence_policy.get('partial_profile', 'Low')
        row['architecture_profile_confidence_label'] = confidence
        same_specific_family = row['final_annotation_scope'] == 'specific_family' and canonical(previous) == canonical(family)
        if same_specific_family and category != DIVERGENT:
            continue
        if row['architecture_audit_decision'] == 'reviewed_architecture_correction' and confidence != 'Very high':
            continue
        label = profile['name']
        if profile.get('long_form_min_length', 0) and row['length'] >= profile['long_form_min_length']:
            label = f'long-form {label}'
        if category == PARTIAL and not label.endswith('candidate'):
            label = f'{label} candidate with partial architecture'
        elif category == DIVERGENT and extra and not profile.get('complete_divergent'):
            feature = ' + '.join(dict.fromkeys(hit[0] for hit in extra))
            label = f'{feature}-containing {label}'
        if same_specific_family:
            row['final_protein_name'] = f'Putative {label}'
            continue
        row.update(final_audited_family=family, final_protein_name=f'Putative {label}',
                   final_annotation_scope='fragment_candidate' if category == PARTIAL else 'divergent_family'
                   if category in {DIVERGENT, SUBSTITUTION} else 'architecture_family_candidate',
                   final_assignment_role='provisional_adhesome_family',
                   architecture_audit_decision='reviewed_family_profile_assignment',
                   architecture_family_evidence_priority='reviewed_family_profile',
                   architecture_naming_rule=profile['id'], architecture_naming_basis=category,
                   architecture_naming_source=config['source']['path'])
