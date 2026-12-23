"""Join the curated orthogroup family inventory to observed domain architectures.

Inventory labels provide family/module context only. Divergent architecture
annotations are derived from the Stage 2 protein architectures within each
orthogroup and retain links to the exact inventory rows used as context.
"""

import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from architecture_assessment import HIT


REQUIRED = ('Tier', 'Branch', 'Role', 'Family', 'Orthogroup', 'Candidates', 'Connected', 'Isolated')
OG_PATTERN = re.compile(r'^OG\d{7}$')


def read_inventory(path):
    if path is None:
        return [], ()
    path = Path(path)
    csv.field_size_limit(16 * 1024 * 1024)
    with path.open('r', encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        fields = tuple(reader.fieldnames or ())
        if len(fields) != len(set(fields)) or set(REQUIRED) - set(fields):
            raise ValueError('Compartment-family inventory requires unique columns: ' + ', '.join(REQUIRED))
        species_fields = tuple(field for field in fields if field not in REQUIRED)
        records, seen = [], set()
        for line, raw in enumerate(reader, 2):
            row = {key: str(value or '').strip() for key, value in raw.items() if key is not None}
            if not any(row.values()):
                continue
            og = row.get('Orthogroup', '')
            family = row.get('Family', '')
            if not OG_PATTERN.fullmatch(og) or not family or not row.get('Role'):
                raise ValueError(f'Invalid inventory family/orthogroup on CSV row {line}')
            try:
                numeric = {name: int(row[name]) for name in ('Candidates', 'Connected', 'Isolated', *species_fields)}
            except (KeyError, ValueError) as exc:
                raise ValueError(f'Invalid inventory count on CSV row {line}') from exc
            if any(value < 0 for value in numeric.values()):
                raise ValueError(f'Negative inventory count on CSV row {line}')
            key = og, family, row.get('Role', ''), row.get('Branch', ''), row.get('Tier', '')
            if key in seen:
                raise ValueError(f'Duplicate inventory family/orthogroup context on CSV row {line}: {og}')
            seen.add(key)
            row['_source_row'] = line
            row['_species_fields'] = species_fields
            records.append(row)
    if not records:
        raise ValueError('Compartment-family inventory is empty')
    return records, species_fields


def _signature(value):
    return tuple(part.split(':', 1)[0].strip() for part in str(value or '').split(';')
                 if part and ':' in part)


def _subsequence(short, long):
    if not short or len(short) >= len(long):
        return False
    cursor = 0
    for item in long:
        if cursor < len(short) and short[cursor] == item:
            cursor += 1
    return cursor == len(short)


def _domain_delta(observed, reference):
    remaining = list(reference)
    delta = []
    for domain in observed:
        if domain in remaining:
            remaining.remove(domain)
        else:
            delta.append(domain)
    return list(dict.fromkeys(delta))


def _display_domain(domain, model_labels):
    label = model_labels.get(domain, domain)
    return label.replace('_', ' ').strip() + ' domain'


def current_inventory(rows):
    """Derive context from the current cohort's independently supported identities."""
    species = tuple(sorted({r['Specie'] for r in rows}))
    groups = defaultdict(list)
    for row in rows:
        og, family = row.get('Orthology_Orthogroup'), row.get('final_audited_family')
        if (og and family and row.get('final_annotation_scope') in ('specific_family', 'broad_family', 'divergent_family')
                and row.get('final_assignment_role') == 'adhesome_family'
                and not re.search(r'exclu|negative|reject', str(row.get('family_decision', '')), re.I)):
            groups[og, family].append(row)
    records = []
    for line, ((og, family), members) in enumerate(sorted(groups.items()), 2):
        counts = Counter(row['Specie'] for row in members)
        records.append(dict(Orthogroup=og, Family=family, Role='Current reviewed family', Branch='', Tier='',
                            Candidates=len(members), Connected=0, Isolated=len(members),
                            _source_row=line, _species_fields=species, **{sp:counts[sp] for sp in species}))
    return records, species


def apply_inventory_architecture_context(rows, observations, inventory_path, policy, domain_groups=None, *, cohort_inventory=False):
    """Annotate OG-linked architecture variants without promoting family identity."""
    if policy.get('schema_version') != '1.0':
        raise ValueError('Architecture inventory policy schema_version must be 1.0')
    if any(policy.get(key) is not False for key in ('inventory_is_identity_evidence',
                                                      'inventory_is_compartment_prediction',
                                                      'allow_family_promotion_from_inventory')):
        raise ValueError('Inventory context must not independently assign identity, compartment or promoted family calls')
    inventory, species_fields = current_inventory(rows) if cohort_inventory else read_inventory(inventory_path)
    inventory_source = str(Path(inventory_path).resolve()) if inventory_path else ('current independently reviewed candidate cohort' if cohort_inventory else 'no historical inventory')
    by_og = defaultdict(list)
    for record in inventory:
        by_og[record['Orthogroup']].append(record)

    model_labels = {model: group for group, models in (domain_groups or {}).items() for model in models}
    min_members = int(policy.get('minimum_variant_members', 2))
    min_species = int(policy.get('minimum_variant_species', 2))
    min_share = float(policy.get('minimum_dominant_architecture_share', 0.5))
    label_limit = int(policy.get('maximum_variant_domains_in_label', 3))
    if min_members < 2 or min_species < 1 or not 0 < min_share <= 1 or label_limit < 1:
        raise ValueError('Invalid architecture inventory divergence thresholds')

    groups = defaultdict(list)
    signatures = [_signature(item.get('consolidated_architecture')) for item in observations]
    for index, row in enumerate(rows):
        og = str(row.get('Orthology_Orthogroup') or '').strip()
        if og and og in by_og:
            groups[og].append(index)
        records = by_og.get(og, ())
        families = sorted({item['Family'] for item in records})
        roles = sorted({item['Role'] for item in records})
        branches = sorted({item['Branch'] for item in records if item['Branch']})
        tiers = sorted({item['Tier'] for item in records if item['Tier']})
        row_context = {
            'architecture_inventory_status': ('not_evaluated_no_orthogroup' if not og else
                'no_inventory_match' if not records else 'multiple_family_contexts' if len(families) > 1 else 'inventory_family_context'),
            'architecture_inventory_row_count': len(records),
            'architecture_inventory_families': ';'.join(families),
            'architecture_inventory_roles': ';'.join(roles),
            'architecture_inventory_branches': ';'.join(branches),
            'architecture_inventory_tiers': ';'.join(tiers),
            'architecture_inventory_source_rows': ';'.join(str(item['_source_row']) for item in records),
            'architecture_inventory_source_file': inventory_source,
            'architecture_inventory_species_counts': json.dumps([
                {'source_row': item['_source_row'], 'family': item['Family'],
                 'counts': {name: int(item[name]) for name in item['_species_fields']}}
                for item in records], ensure_ascii=True, separators=(',', ':')),
            'architecture_variant_status': ('not_evaluated_no_inventory_match' if not records else 'not_compared'),
            'architecture_variant_relation': '',
            'architecture_variant_domains': '',
            'architecture_variant_annotation': '',
            'architecture_divergence_provenance': '',
            'architecture_variant_member_count': 0,
            'architecture_variant_species_count': 0,
        }
        observations[index].update(row_context)

    summaries = []
    for og, indices in sorted(groups.items()):
        by_signature = defaultdict(list)
        for index in indices:
            if signatures[index]:
                by_signature[signatures[index]].append(index)
        # Compare exact observed signatures so a low-level variant inside a
        # similarity-based subgroup is not hidden by that broader clustering.
        subgroup_profiles = []
        for signature, members in by_signature.items():
            species_count = len({str(rows[index].get('Specie') or '') for index in members})
            subgroup_labels = sorted({str(observations[index].get('architecture_subgroup') or '')
                                      for index in members if observations[index].get('architecture_subgroup')})
            subgroup_profiles.append({'subgroup': ';'.join(subgroup_labels), 'members': members,
                                      'signature': signature, 'species_count': species_count})
        if not subgroup_profiles:
            continue
        max_size = max(len(profile['members']) for profile in subgroup_profiles)
        dominant = [profile for profile in subgroup_profiles if len(profile['members']) == max_size]
        dominant_profile = (dominant[0] if len(dominant) == 1 and max_size / len(indices) >= min_share
                            else None)
        inventory = by_og[og]
        families = sorted({item['Family'] for item in inventory})
        for profile in subgroup_profiles:
            members, signature = profile['members'], profile['signature']
            for index in members:
                evidence = {
                    'orthogroup': og,
                    'inventory_families': ';'.join(families),
                    'inventory_rows': ';'.join(str(item['_source_row']) for item in inventory),
                    'observed_architecture': ';'.join(signatures[index]),
                    'comparison_architecture': ';'.join(dominant_profile['signature']) if dominant_profile else '',
                    'architecture_subgroup': observations[index].get('architecture_subgroup', ''),
                    'variant_members': len(members),
                    'variant_species': profile['species_count'],
                }
                obs = observations[index]
                if not dominant_profile:
                    status, relation, delta = 'ambiguous_no_dominant_architecture', 'alternative_architecture_review', []
                elif profile['signature'] == dominant_profile['signature']:
                    status, relation, delta = 'dominant_architecture', 'inventory_associated_architecture', []
                else:
                    dominant_sig = dominant_profile['signature']
                    if _subsequence(dominant_sig, signature):
                        relation, delta = 'expanded_architecture_variant', _domain_delta(signature, dominant_sig)
                    elif _subsequence(signature, dominant_sig):
                        relation, delta = 'reduced_architecture_fragment', _domain_delta(dominant_sig, signature)
                    else:
                        relation, delta = 'alternative_domain_architecture', list(dict.fromkeys(signature))
                    adequate = len(members) >= min_members and profile['species_count'] >= min_species
                    status = 'supported_divergent_architecture' if adequate else 'singleton_or_low_support_divergence_review'
                can_label = (status == 'supported_divergent_architecture' and len(families) == 1 and bool(delta))
                context_family = families[0] if len(families) == 1 else ''
                domain_text = ' + '.join(_display_domain(domain, model_labels) for domain in delta[:label_limit])
                if can_label and relation == 'expanded_architecture_variant':
                    annotation = f'Putative {domain_text}-expanded architecture associated with {context_family}'
                elif can_label and relation == 'reduced_architecture_fragment':
                    annotation = f'Putative {domain_text}-containing architecture fragment associated with {context_family}'
                elif can_label:
                    annotation = f'Putative alternative domain architecture associated with {context_family}'
                else:
                    annotation = ''
                provenance = json.dumps(evidence, ensure_ascii=True, sort_keys=True, separators=(',', ':'))
                obs.update(architecture_variant_status=status, architecture_variant_relation=relation,
                           architecture_variant_domains=';'.join(delta), architecture_variant_annotation=annotation,
                           architecture_divergence_provenance=provenance,
                           architecture_variant_member_count=len(members),
                           architecture_variant_species_count=profile['species_count'])
            summaries.append({
                'orthogroup': og, 'architecture_subgroup': profile['subgroup'],
                'inventory_family_contexts': ';'.join(families),
                'inventory_roles': ';'.join(sorted({item['Role'] for item in inventory})),
                'inventory_branches': ';'.join(sorted({item['Branch'] for item in inventory if item['Branch']})),
                'inventory_tiers': ';'.join(sorted({item['Tier'] for item in inventory if item['Tier']})),
                'inventory_source_rows': ';'.join(str(item['_source_row']) for item in inventory),
                'architecture_signature': ';'.join(signature), 'members': len(members),
                'species': profile['species_count'], 'orthogroup_members_in_audit': len(indices),
                'dominant_architecture_subgroup': dominant_profile['subgroup'] if dominant_profile else '',
                'dominant_architecture_signature': ';'.join(dominant_profile['signature']) if dominant_profile else '',
                'variant_relation': observations[members[0]].get('architecture_variant_relation', ''),
                'variant_status': observations[members[0]].get('architecture_variant_status', ''),
                'variant_domains': observations[members[0]].get('architecture_variant_domains', ''),
                'variant_annotation': observations[members[0]].get('architecture_variant_annotation', ''),
            })

    metadata = {
        'path': inventory_source,
        'policy_schema_version': policy['schema_version'],
        'policy_thresholds': {'minimum_variant_members': min_members,
                              'minimum_variant_species': min_species,
                              'minimum_dominant_architecture_share': min_share,
                              'maximum_variant_domains_in_label': label_limit},
        'rows': len(inventory), 'orthogroups': len(by_og),
        'orthogroups_with_multiple_family_contexts': sum(len({r['Family'] for r in values}) > 1
                                                         for values in by_og.values()),
        'proteins_with_inventory_match': sum(bool(row.get('architecture_inventory_row_count')) for row in observations),
        'proteins_with_supported_divergent_architecture': sum(
            row.get('architecture_variant_status') == 'supported_divergent_architecture' for row in observations),
        'variant_status_counts': dict(Counter(row.get('architecture_variant_status', '') for row in observations)),
        'species_columns': list(species_fields),
        'family_assignment_effect': 'inventory-linked promotion requires a reviewed coordinate signature',
    }
    return observations, summaries, metadata


def ordered_locations(hits, pattern):
    """Match each required occurrence to a distinct, non-overlapping location."""
    matched = []
    end = 0
    for token in pattern:
        hit = min((hit for hit in hits if hit[0] == token and hit[1] > end),
                  key=lambda item: (item[2], item[1]), default=None)
        if hit is None:
            return []
        matched.append(hit)
        end = hit[2]
    return matched


def reviewed_pattern(row, hits, rule):
    length = row['length']
    if length > rule.get('maximum_length', length):
        return None
    if any(ordered_locations(hits, [domain] * (count + 1))
           for domain, count in rule.get('maximum_domain_copies', {}).items()):
        return None
    locations = ordered_locations(hits, rule['order'])
    if not locations:
        return None
    terminal = rule.get('last_domain_end_within_c_terminal_residues', length)
    if (length - locations[-1][2] > terminal
            or locations[0][1] / length < rule.get('first_domain_min_sequence_fraction', 0)):
        return None
    diagnostic = rule.get('diagnostic_cdd')
    discriminators = []
    if diagnostic:
        for hit in HIT.finditer(row['NCBI_CDD_architecture']):
            name, start, end = hit[1].strip(), int(hit[2]), int(hit[3])
            if name.casefold() != diagnostic['model'].casefold() or not 1 <= start <= end <= length:
                continue
            if any(group == diagnostic['overlaps_core']
                   and 2 * (min(end, right) - max(start, left) + 1) >= min(end - start + 1, right - left + 1)
                   for group, left, right in locations):
                discriminators.append((name, start, end))
        if not discriminators:
            return None
    return locations, discriminators


def apply_reviewed_variants(rows, inventory_path, policy, canonical):
    inventory, _ = read_inventory(inventory_path)
    references = {(row['Orthogroup'], row['Family']): row['_source_row'] for row in inventory}
    by_group = defaultdict(list)
    portable_ids = set(policy.get('portable_rules', ()))
    portable = []
    for rule in policy.get('reviewed_variants', ()):
        if (not rule['core'] or not (rule['feature'] or rule.get('diagnostic_cdd'))
                or Counter(rule['order']) != Counter(rule['core']) + Counter(rule['feature'])):
            raise ValueError(f"Invalid core/feature architecture pattern: {rule['id']}")
        for group in rule['orthogroups']:
            source_row = references.get((group, rule['inventory_family']))
            if source_row is not None:
                by_group[group].append((rule, source_row))
        if rule['id'] in portable_ids:
            if not rule['feature'] or len(rule['order']) < 2:
                raise ValueError(f"Portable divergent rule requires a core and separate feature: {rule['id']}")
            portable.append(rule)
    if portable_ids - {rule['id'] for rule in portable}:
        raise ValueError('Unknown portable divergent rule')

    for row in rows:
        row['architecture_reviewed_variant_status'] = 'no_reviewed_variant_for_group'
        row['architecture_reviewed_variant_route'] = ''
        row['architecture_reviewed_variant_rule'] = ''
        row['architecture_reviewed_variant_provenance'] = ''
        candidates = by_group.get(row.get('Orthology_Orthogroup'), ())
        if (row.get('invalid_domain_coordinates')
                or re.search(r'exclu|negative|reject', str(row.get('family_decision', '')), re.I)):
            if candidates:
                row['architecture_reviewed_variant_status'] = 'excluded_or_invalid_architecture'
            continue
        hits = [(hit[1], int(hit[2]), int(hit[3]))
                for hit in HIT.finditer(row['consolidated_architecture'])]
        matches = [(rule, source_row, evidence) for rule, source_row in candidates
                   if (evidence := reviewed_pattern(row, hits, rule))]
        route = 'inventory_linked'
        if not matches and (not row['final_audited_family'] or row['final_annotation_scope'] in {'broad_family', 'fragment_candidate'}):
            route = 'divergent_library_fallback'
            matches = [(rule, None, evidence) for rule in portable
                       if (evidence := reviewed_pattern(row, hits, rule))]
        if not candidates and not matches:
            continue
        if len(matches) != 1:
            row['architecture_reviewed_variant_status'] = ('competing_reviewed_variants' if matches else
                                                          'no_matching_reviewed_variant')
            continue
        rule, source_row, (locations, discriminators) = matches[0]
        family = rule['family']
        existing = canonical(row['final_audited_family'])
        row['architecture_reviewed_variant_rule'] = rule['id']
        row['architecture_reviewed_variant_route'] = route
        row['architecture_reviewed_variant_provenance'] = json.dumps({
            'rule': rule['id'], 'orthogroup': row['Orthology_Orthogroup'],
            'route': route,
            'inventory_family': rule['inventory_family'], 'inventory_row': source_row,
            'reference_source': policy['reviewed_architecture_source'],
            'reference_example_proteins': rule['example_proteins'],
            'observed_pattern': locations, 'core': rule['core'], 'extra_features': rule['feature'],
            'observed_discriminating_cdd_locations': discriminators,
            'prior_family': row['final_audited_family'], 'prior_decision': row['architecture_audit_decision'],
        }, ensure_ascii=True, separators=(',', ':'))
        if ((existing and existing != canonical(family))
                or row['final_assignment_role'] == 'alternate_family'
                or row['architecture_audit_decision'] == 'reviewed_architecture_correction'):
            row['architecture_reviewed_variant_status'] = 'conflict_with_existing_assignment'
            continue
        row.update(architecture_reviewed_variant_status='assigned', architecture_variant_annotation=rule['label'],
                   architecture_context_family_label=rule['label'],
                   architecture_context_status='reviewed_inventory_variant',
                   architecture_context_feature_domains=';'.join(rule['feature'] or [hit[0] for hit in discriminators]),
                   final_protein_name=f"Putative {rule['label']} protein")
        if row['final_annotation_scope'] != 'specific_family':
            row.update(final_audited_family=family, final_annotation_scope='divergent_family',
                       final_assignment_role='provisional_adhesome_family',
                       architecture_audit_decision='reviewed_divergent_architecture_assignment',
                       architecture_family_evidence_priority='reviewed_variant_architecture',
                       architecture_naming_rule=rule['id'],
                       architecture_naming_basis=('Observed ordered domains match a reviewed divergent library pattern'
                                                  if route == 'divergent_library_fallback' else
                                                  'Observed domains match a reviewed inventory-linked architecture'),
                       architecture_naming_source=policy['reviewed_architecture_source']['path'])
