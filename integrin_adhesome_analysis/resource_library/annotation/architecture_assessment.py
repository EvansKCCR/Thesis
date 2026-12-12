"""Assess observed Pfam/CDD signatures and compare architecture within orthogroups."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
import re
from statistics import median

from family_identity import observed_text


HIT = re.compile(r"([^;:\t]+):(\d+)-(\d+)")


@dataclass(frozen=True)
class Domain:
    group: str
    start: int
    end: int


def sequence_features(pfam, cdd, length, aliases, prefixes):
    groups = defaultdict(list)
    names = defaultdict(set)
    invalid = 0
    for source, value in enumerate((pfam, cdd)):
        for match in HIT.finditer(observed_text(value)):
            name, start, end = match[1].strip(), int(match[2]), int(match[3])
            if not (1 <= start <= end <= length):
                invalid += 1
                continue
            group = aliases.get(name) or next((group for prefix, group in prefixes
                                               if name.startswith(prefix)), name)
            groups[group].append((source, start, end))
            names[name].add(start)
    domains = []
    for group, hits in groups.items():
        anchors = []
        for source, start, end in sorted(hits):
            for a, b in anchors:
                overlap = max(0, min(end, b) - max(start, a) + 1)
                span = end - start + 1 if source == 0 else b - a + 1
                if overlap >= 0.5 * min(span, b - a + 1):
                    break
            else:
                anchors.append((start, end))
        domains.extend(Domain(group, start, end) for start, end in anchors)
    return tuple(sorted(domains, key=lambda d: (d.start, d.end, d.group))), names, invalid


def matching_rules(rules, domains, names, length):
    starts = defaultdict(set)
    for domain in domains:
        starts[domain.group].add(domain.start)
    groups = Counter(d.group for d in domains)

    @lru_cache(maxsize=None)
    def positions(token):
        if token in starts:
            return sorted(starts[token])
        return sorted({start for name, values in names.items()
                       if name == token or name.startswith(token + '_') for start in values})

    matches = []
    for rule in rules:
        if (length < rule.get('min_length', 0) or length > rule.get('max_length', length)
                or any(positions(token) for token in rule.get('forbidden', ()))
                or any(not positions(token) for token in rule['required'])
                or any(groups[group] < count for group, count in rule.get('min_repeats', ()))):
            continue
        previous = 0
        for token in rule.get('order', ()):
            current = next((start for start in positions(token) if start > previous), None)
            if current is None:
                break
            previous = current
        else:
            score = (3 * len(rule['required']) + sum(bool(positions(t)) for t in rule.get('optional', ()))
                     + 2 * len(rule.get('min_repeats', ())))
            matches.append((score, rule))
    return sorted(matches, key=lambda match: -match[0])


@lru_cache(maxsize=8192)
def similarity(a, b):
    counts_a, counts_b = Counter(a), Counter(b)
    union = sum((counts_a | counts_b).values())
    if not a or not b:
        return 0.0
    copies = sum((counts_a & counts_b).values()) / union

    def collapsed(values):
        return [group for i, group in enumerate(values) if i == 0 or group != values[i - 1]]

    order_a, order_b = collapsed(a), collapsed(b)
    previous = [0] * (len(order_b) + 1)
    for group in order_a:
        current = [0]
        for i, other in enumerate(order_b):
            current.append(previous[i] + 1 if group == other else max(current[-1], previous[i + 1]))
        previous = current
    return 0.65 * copies + 0.35 * previous[-1] / max(len(order_a), len(order_b))


def partition(indices, rows, signatures):
    def rank(i):
        return -len(signatures[i]), -rows[i]['length'], rows[i]['Specie'], rows[i]['protein_id']

    clusters = []
    for i in sorted(indices, key=rank):
        scores = [similarity(signatures[i], signatures[group[0]]) for group in clusters]
        if scores and max(scores) >= 0.72:
            clusters[scores.index(max(scores))].append(i)
        else:
            clusters.append([i])
    for group in clusters:
        group.sort(key=lambda i: (-sum(similarity(signatures[i], signatures[j]) for j in group), rank(i)))
    return sorted(clusters, key=lambda group: (-len(group), rank(group[0])))


def variant_flags(row, domains, reference, median_length):
    length = row['length']
    flags = []
    if length < 0.7 * median_length:
        flags.append('shorter_than_orthogroup_architecture_subgroup')
    if length > 1.5 * median_length:
        flags.append('longer_than_orthogroup_architecture_subgroup')
    a, b = tuple(d.group for d in domains), tuple(d.group for d in reference)
    if a and len(a) < len(b):
        if a == b[:len(a)]:
            flags.append('possible_C_terminal_domain_loss')
        if a == b[-len(a):]:
            flags.append('possible_N_terminal_domain_loss')
        if any(a == b[i:i + len(a)] for i in range(1, len(b) - len(a))):
            flags.append('possible_internal_fragment')
    for group, count in sorted(Counter(b).items()):
        copies = a.count(group)
        if count >= 2 and copies < count:
            flags.append(f'reduced_repeat_count:{group}')
        if copies > count + 1:
            flags.append(f'expanded_repeat_count:{group}')
    if any(right.start - left.end - 1 > max(250, 0.3 * length)
           for left, right in zip(domains, domains[1:])):
        flags.append('long_unannotated_interdomain_interval')
    return flags


def assess(rows, configuration):
    aliases = {name: group for group, names in configuration['domain_groups'].items() for name in names}
    domains, signatures, output = [], [], []
    orthogroups = defaultdict(list)
    for i, row in enumerate(rows):
        ds, names, invalid = sequence_features(row['Pfam_architecture'], row['NCBI_CDD_architecture'],
                                               row['length'], aliases, configuration['prefix_groups'])
        domains.append(ds)
        signatures.append(tuple(d.group for d in ds))
        matches = matching_rules(configuration['rules'], ds, names, row['length'])
        top = [rule for score, rule in matches if score == matches[0][0]]
        rule = top[0] if len({r['family'] for r in top}) == 1 else {}
        status = ('no_observed_domains' if not ds else 'unresolved' if not top else
                  'competing_family_rules' if not rule else 'architecture_supported'
                  if len(rule['required']) >= 2 else 'family_affinity_only')
        output.append({
            'architecture_state': 'orthogroup_reference_unavailable' if ds else 'no_observed_domains',
            'architecture_subgroup': '', 'architecture_similarity': '', 'architecture_review_flags': [],
            'invalid_domain_coordinates': invalid,
            'consolidated_architecture': ';'.join(f'{d.group}:{d.start}-{d.end}' for d in ds),
            'architecture_rule_status': status,
            'architecture_proposed_family': rule.get('family', ''),
            'architecture_proposed_protein_name': rule.get('protein', ''),
            'architecture_workflow_family': rule.get('workflow_family', ''),
            'architecture_matched_rules': ';'.join(dict.fromkeys(r['family'] for _, r in matches)),
            'architecture_diagnostic_requirements': ';'.join(rule.get('required', ())),
        })
        if row['Orthology_Orthogroup']:
            orthogroups[row['Orthology_Orthogroup']].append(i)

    subgroups = []
    for orthogroup, indices in sorted(orthogroups.items()):
        for rank, group in enumerate(partition(indices, rows, signatures), 1):
            representative = group[0]
            label = f'{orthogroup}-A{rank}'
            typical_length = median(rows[i]['length'] for i in group)
            families = Counter(output[i]['architecture_proposed_family'] for i in group
                               if output[i]['architecture_proposed_family'])
            subgroups.append({'orthogroup': orthogroup, 'architecture_subgroup': label,
                              'members': len(group), 'orthogroup_members': len(indices),
                              'representative_species': rows[representative]['Specie'],
                              'representative_protein_id': rows[representative]['protein_id'],
                              'median_length': typical_length,
                              'representative_architecture': output[representative]['consolidated_architecture'],
                              'family_proposals': ';'.join(f'{family}={count}' for family, count in sorted(families.items())),
                              'member_ids': ';'.join(f'{rows[i]["Specie"]}:{rows[i]["protein_id"]}' for i in group)})
            for i in group:
                result = output[i]
                result['architecture_subgroup'] = label
                if not domains[i]:
                    continue
                peers = [j for j in group if j != i]
                if not peers:
                    if len(indices) > 1:
                        result['architecture_review_flags'].append('singleton_architecture_subgroup')
                    continue
                peer = representative if i != representative else peers[0]
                score = similarity(signatures[i], signatures[peer])
                result['architecture_similarity'] = round(score, 3)
                result['architecture_state'] = ('conserved_architecture' if score >= 0.85 else
                                                'divergent_architecture' if score >= 0.60 else 'discordant_architecture')
                result['architecture_review_flags'].extend(variant_flags(rows[i], domains[i], domains[peer], typical_length))
                if rank > 1:
                    result['architecture_review_flags'].append('alternative_architecture_subgroup')
    return output, subgroups
