"""Link supplied architecture examples and resolve reviewed family umbrellas."""

import csv
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache

from architecture_assessment import HIT
from architecture_cdd_resolution import specific_hits
from architecture_family_profiles import DIVERGENT, MATCH, NO_MATCH, PARTIAL, row_locations


EXAMPLE_HIT = re.compile(r"(.+) \((\d+)-(\d+)\)")


def model_key(name):
    return name.strip().casefold().replace('–', '-')


def example_signature(hits, aliases):
    """Collapse overlapping representations of a domain in a supplied example."""
    footprint = defaultdict(list)
    for name, start, end in sorted(hits, key=lambda hit: (hit[1], hit[2], hit[0])):
        token = model_key(name)
        token = aliases.get(token, token)
        if not any(min(end, right) >= max(start, left) for left, right in footprint[token]):
            footprint[token].append((start, end))
    return tuple(name for _, _, name in sorted((left, right, name) for name, spans in footprint.items()
                                               for left, right in spans))


def read_examples(path, aliases):
    by_label, by_signature = defaultdict(list), defaultdict(list)
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if reader.fieldnames != ['protein_family', 'observed_architecture_example']:
            raise ValueError(f'Invalid family architecture catalogue headers: {path}')
        for line, row in enumerate(reader, 2):
            label = (row.get('protein_family') or '').strip()
            hits = []
            for part in (row.get('observed_architecture_example') or '').split(' -> '):
                hit = EXAMPLE_HIT.fullmatch(part.strip())
                if hit is None or not 1 <= int(hit[2]) <= int(hit[3]):
                    raise ValueError(f'Invalid example architecture on catalogue row {line}')
                hits.append((hit[1], int(hit[2]), int(hit[3])))
            if not label or None in row:
                raise ValueError(f'Invalid example label or column count on catalogue row {line}')
            by_label[label].append(line)
            by_signature[example_signature(hits, aliases)].append([label, line])
    return by_label, by_signature


@lru_cache(maxsize=None)
def domain_choices(token):
    return frozenset(model_key(name) for name in token.split('|'))


def first_ordered_match(hits, alternatives):
    """Find one ordered footprint for each required domain or reviewed alternative."""
    for pattern in alternatives:
        matched = []
        end = 0
        for token in pattern:
            hit = min((hit for hit in hits if hit[0] in domain_choices(token) and hit[1] > end),
                      key=lambda hit: (hit[2], hit[1]), default=None)
            if hit is None:
                break
            matched.append(hit)
            end = hit[2]
        else:
            if matched:
                return matched
    return []


def overlapping(a, b):
    _, start, end = a
    _, left, right = b
    return 2 * (min(end, right) - max(start, left) + 1) >= min(end - start + 1, right - left + 1)


def resolve_subfamilies(family, hits, core, native):
    matches = []
    for child in family.get('subfamilies', ()):
        signature = first_ordered_match(hits, child.get('signature', ()))
        required = first_ordered_match(hits, child.get('required', ()))
        if child.get('required') and not required:
            continue
        names = {model_key(name) for name in child.get('specific_cdd', ())}
        diagnostics = [hit for hit in native if model_key(hit['short_name']) in names
                       and any(overlapping((hit['short_name'], hit['start'], hit['end']), anchor)
                               for anchor in required or core)]
        if signature or diagnostics:
            matches.append({'label': child['label'], 'signature': signature,
                            'specific_cdd': [[hit['accession'], hit['short_name'], hit['start'], hit['end']]
                                             for hit in diagnostics],
                            'independent_loci': max(len(signature), len(required or core)),
                            'source': child.get('source', '')})
    return matches


def annotate_umbrellas(rows, catalogue, config, architecture_rules, cdd_index, canonical):
    if config.get('version') != '1.0':
        raise ValueError('Architecture umbrella rules require version 1.0')
    aliases = {model_key(name): model_key(group) for group, names in architecture_rules['domain_groups'].items()
               for name in names}
    aliases.update({'ankyrin repeat': 'ank', 'spectrin repeat': 'spectrin',
                    'protein kinase': 'kinase', 'small gtpase': 'small_gtpase'})
    labels, signatures = read_examples(catalogue, aliases)
    rules = []
    for rule in config['families']:
        missing = set(rule['examples']) - labels.keys()
        if missing:
            raise ValueError(f"Unknown example labels in {rule['id']}: {sorted(missing)}")
        rules.append((rule, {canonical(name) for name in [rule['family'], *rule.get('compatible', ())]}))

    for row in rows:
        row.update(architecture_family_umbrella='', architecture_subfamily='',
                   architecture_umbrella_status='not_matched', architecture_subfamily_status='not_evaluated',
                   architecture_umbrella_evidence='', architecture_catalogue_example_matches='',
                   architecture_catalogue_profile_status='no_exact_reviewed_profile_match',
                   architecture_catalogue_profile_count=0,
                   architecture_catalogue_profile_reference_ids='')
        if row.get('invalid_domain_coordinates') or re.search(r'exclu|negative|reject', row.get('family_decision', ''), re.I):
            row['architecture_umbrella_status'] = 'excluded_or_invalid'
            continue
        consolidated = [(hit[1], int(hit[2]), int(hit[3])) for hit in HIT.finditer(row['consolidated_architecture'])]
        examples = signatures.get(example_signature(consolidated, aliases), ())
        if examples:
            row['architecture_catalogue_example_matches'] = json.dumps(examples, ensure_ascii=True, separators=(',', ':'))
            row['architecture_catalogue_profile_status'] = 'exact_reviewed_profile_match'
            row['architecture_catalogue_profile_count'] = len(examples)
            reference_ids = sorted({match.group(1) for label, _ in examples
                                    for match in re.finditer(r'(?<![A-Z0-9])([A-Z0-9]{6,10})(?=\s)', label)})
            row['architecture_catalogue_profile_reference_ids'] = ';'.join(reference_ids)
        native = specific_hits(cdd_index.get((row['Specie'], row['protein_id']), ()), row['length'])
        hits = [(model_key(name), start, end) for name, start, end in row_locations(row, {})]
        hits.extend((model_key(hit['short_name']), hit['start'], hit['end']) for hit in native)
        matches = []
        for rule, allowed in rules:
            core = first_ordered_match(hits, rule['core'])
            if core:
                matches.append((rule, allowed, core, True))
            elif partial := first_ordered_match(hits, rule.get('partial', ())):
                matches.append((rule, allowed, partial, False))
        previous = canonical(row['final_audited_family'])
        if previous and matches:
            compatible = [match for match in matches if previous in match[1]]
            if not compatible:
                row['architecture_umbrella_status'] = 'conflict_with_previous_family'
                row['architecture_umbrella_evidence'] = json.dumps({'prior_family': previous,
                    'observed_umbrella_candidates': [match[0]['id'] for match in matches]}, separators=(',', ':'))
                continue
            matches = compatible
        complete = [match for match in matches if match[3]]
        matches = complete or matches
        if len(matches) != 1:
            if matches:
                row['architecture_umbrella_status'] = 'competing_umbrellas'
                row['architecture_umbrella_evidence'] = json.dumps({'observed_umbrella_candidates':
                    [match[0]['id'] for match in matches]}, separators=(',', ':'))
            continue
        rule, _, core, is_complete = matches[0]
        extras = []
        for feature in rule.get('extra_features', ()):
            extra = next((hit for hit in hits if hit[0] in domain_choices(feature)
                          and all(hit[2] < start or hit[1] > end for _, start, end in core)), None)
            if extra:
                extras.append(extra)
        children = resolve_subfamilies(rule, hits, core, native) if is_complete else []
        resolved_child = children[0] if len(children) == 1 and children[0]['independent_loci'] >= 2 else None
        child_status = ('resolved' if resolved_child else 'competing_subfamilies' if len(children) > 1 else
                        'single_locus_diagnostic' if children else
                        'umbrella_only' if is_complete else 'partial_core')
        row.update(architecture_family_umbrella=rule['label'],
                   architecture_subfamily=resolved_child['label'] if resolved_child else '',
                   architecture_umbrella_status='complete_core' if is_complete else 'partial_core',
                   architecture_subfamily_status=child_status,
                   architecture_umbrella_evidence=json.dumps({
                       'rule': rule['id'], 'matched_core': core, 'extra_features': extras,
                       'subfamily_evidence': children, 'prior_family': row['final_audited_family'],
                       'prior_decision': row['architecture_audit_decision'],
                       'catalogue_example_rows': {label: labels[label] for label in rule['examples']},
                   }, ensure_ascii=True, separators=(',', ':')))
        if is_complete and extras and row['architecture_match'] == MATCH:
            row['architecture_match'] = DIVERGENT
            row['architecture_match_basis'] = f"reviewed umbrella core with extra domain: {rule['id']}"
        if is_complete and not previous and row['final_annotation_scope'] in {'domain_only', 'unresolved'}:
            name = rule['label']
            if extras:
                known_names = {'lam_g': 'laminin-G', 'vwc': 'VWC', 'pf00093': 'VWC',
                               'myth4': 'MyTH4', 'c2': 'C2', 'mit': 'MIT', 'pf04212': 'MIT',
                               'integrase_h2c2': 'integrase H2C2', 'grx_picot_like': 'PICOT-like glutaredoxin'}
                feature_label = ' + '.join(dict.fromkeys(known_names.get(hit[0], hit[0]) for hit in extras))
                name = f'{feature_label}-containing {name}'
            row.update(final_audited_family=rule['family'], final_protein_name=f'Putative {name} candidate',
                       final_annotation_scope='divergent_family' if extras else 'broad_family',
                       final_assignment_role='provisional_adhesome_family',
                       architecture_audit_decision='reviewed_architecture_umbrella_assignment',
                       architecture_family_evidence_priority='reviewed_architecture_umbrella',
                       architecture_naming_basis='Observed ordered domains match a reviewed umbrella core',
                       architecture_naming_rule=rule['id'], architecture_naming_source=catalogue.name)
            if row['architecture_match'] in {NO_MATCH, PARTIAL}:
                row['architecture_match'] = DIVERGENT if extras else MATCH
                row['architecture_match_basis'] = f"reviewed umbrella core: {rule['id']}"
    return {'catalogue_rows': sum(map(len, labels.values())), 'catalogue_labels': len(labels),
            'reviewed_umbrellas': len(rules),
            'proteins_with_matching_catalogue_examples': sum(bool(row['architecture_catalogue_example_matches'])
                                                             for row in rows),
            'proteins_with_exact_reviewed_profile_match': sum(
                row['architecture_catalogue_profile_status'] == 'exact_reviewed_profile_match' for row in rows),
            'distinct_positive_control_accessions_matched': len({
                accession for row in rows
                for accession in row['architecture_catalogue_profile_reference_ids'].split(';') if accession}),
            'umbrella_status_counts': dict(Counter(row['architecture_umbrella_status'] for row in rows)),
            'subfamily_status_counts': dict(Counter(row['architecture_subfamily_status'] for row in rows))}
