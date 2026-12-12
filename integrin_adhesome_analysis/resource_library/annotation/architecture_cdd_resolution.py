"""Resolve a compatible domain architecture with a uniquely diagnostic CDD hit."""

from collections import defaultdict
from functools import lru_cache
import re

from cdd_evidence import interpretation
from family_identity import combined_domains, distinct_footprints, model_counts, ordered_core
from stage2_resolution import ANCESTORS, BROAD_LABELS


SIGNATURE_SOURCE = 'https://www.ncbi.nlm.nih.gov/Structure/cdd/cdd_help.shtml'
HYPOTHESIS_FIELDS = ('putative_audited_family', 'retained_stage1_family', 'stage1_family_hypothesis',
                     'identity_competitors', 'equally_ranked_hypotheses', 'alternative_family_hypotheses')


def structured_cdd_rows(rows, embedded, supplemental):
    """Index coordinate-bearing CDD annotations by the same key as Stage 2."""
    by_protein = defaultdict(list)
    for row in rows:
        by_protein[row['protein_id']].append((row['Specie'], row['protein_id']))
    result = defaultdict(list)
    for hit in embedded:
        keys = by_protein.get(hit['sequence_id'], ())
        if len(keys) > 1:
            raise ValueError('CDD worksheet has a protein ID shared across species. Use --skip-cdd-worksheet with species-keyed target hits.')
        if keys and hit.get('short_name'):
            result[keys[0]].append(hit)
    for hit in supplemental:
        key = hit['Specie'], hit['protein_id']
        if key not in by_protein.get(hit['protein_id'], ()):
            raise ValueError(f'Supplemental CDD hit has no matching Stage 2 protein: {key}')
        if hit.get('short_name'):
            result[key].append(hit)
    return result


def specific_hits(records, length):
    """Use NCBI's reported specific native CDD hits for newly resolved names."""
    hits = {}
    blocked = set()
    for record in records:
        name = str(record.get('short_name') or '').strip()
        accession = str(record.get('accession') or '').strip()
        try:
            start, end = (int(record[key]) for key in ('start', 'end'))
        except (TypeError, ValueError, KeyError):
            continue
        if not name or not re.fullmatch(r'cd\d+', accession, re.I) or not 1 <= start <= end <= length:
            continue
        key = accession.casefold(), start, end
        incomplete = str(record.get('incomplete') or '').strip().casefold()
        evidence = interpretation(dict(record, accession=accession))
        if not evidence['specific'] or incomplete not in {'', '-', 'none', 'false', '0', 'complete', 'n/a'}:
            blocked.add(key)
            continue
        hits[key] = dict(record, short_name=name, accession=accession, start=start, end=end)
    return [hits[key] for key in sorted(hits.keys() - blocked)]


def complete_architecture(rule, observed, counts, length):
    groups = rule['required_groups']
    core = {model for group in groups for model in group['models']}
    bounds = rule.get('length_range')
    return (bool(groups)
            and (not bounds or bounds[0] <= length <= bounds[1])
            and any(hit['model'] in core and 'Pfam' in hit['sources'] for hit in observed)
            and all(len(distinct_footprints(observed, set(group['models']))) >= group['count'] for group in groups)
            and all(counts[model] <= maximum for model, maximum in rule.get('maximum_model_counts', {}).items())
            and ordered_core(observed, rule))


class CDDResolver:
    def __init__(self, rules, canonical, shared, overrides):
        self.canonical = canonical
        self.shared = shared
        self.architecture_rules = [(rule, canonical(rule['family'])) for rule in rules
                                   if rule.get('required_groups')]
        self.rules = []
        for rule in rules:
            if not rule.get('specific_cdd_pattern') or not rule.get('required_groups'):
                continue
            key = canonical(rule['family'])
            pattern = overrides.get(key) or re.compile(rule['specific_cdd_pattern'], re.I)
            parents = {canonical(label) for label in rule.get('parents', ())}
            self.rules.append((rule, key, parents, pattern))

    def complete_pfam_architectures(self, pfam_hits, length):
        """Return complete, multi-domain Pfam architectures from identity rules.

        This deliberately ignores CDD observations. A family qualifies here only
        when every configured core group can be satisfied by located Pfam models,
        including configured order and copy limits. CDD is evaluated separately
        as a higher-resolution discriminator after this architecture eligibility
        check.
        """
        observations = [dict(model=model, start=start, end=end, sources={'Pfam'}, cdd_models=set())
                        for model, start, end in pfam_hits if re.fullmatch(r'PF\d{5}', model, re.I)]
        counts = model_counts(observations)
        candidates = defaultdict(list)
        for rule, family in self.architecture_rules:
            groups = rule.get('required_groups', ())
            if len(groups) < 2 or rule.get('no_auto_promotion') or rule.get('user_inspection_required'):
                continue
            pfam_groups = []
            for group in groups:
                models = [model for model in group.get('models', ()) if re.fullmatch(r'PF\d{5}', model, re.I)]
                if not models:
                    break
                pfam_groups.append(dict(group, models=models))
            if len(pfam_groups) != len(groups):
                continue
            pfam_rule = dict(rule, required_groups=pfam_groups)
            if (rule.get('length_range') and not rule['length_range'][0] <= length <= rule['length_range'][1]):
                continue
            if any(len(distinct_footprints(observations, set(group['models']))) < group.get('count', 1)
                   for group in pfam_groups):
                continue
            if any(counts[model] > maximum for model, maximum in rule.get('maximum_model_counts', {}).items()):
                continue
            if not ordered_core(observations, pfam_rule):
                continue
            candidates[family].append(rule['id'])
        return dict(candidates)

    @lru_cache(maxsize=4096)
    def matching_rules(self, name):
        if self.shared.fullmatch(name):
            return ()
        return tuple(i for i, (_, _, _, pattern) in enumerate(self.rules) if pattern.search(name))

    def resolve(self, row, pfam_hits, records, hits, reference, architecture_hypotheses=()):
        if not hits:
            return ('no_qualifying_specific_hit' if records else 'no_structured_cdd_evidence'), [], None
        diagnostic = defaultdict(list)
        for hit in hits:
            for index in self.matching_rules(hit['short_name']):
                diagnostic[index].append(hit)
        if not diagnostic:
            return 'no_family_diagnostic_hit', [], None

        observations = combined_domains(dict(row, NCBI_CDD_hits=records), pfam_hits)
        counts = model_counts(observations)
        hypotheses = {self.canonical(label) for field in HYPOTHESIS_FIELDS
                      for label in re.split(r'[;|]', str(row.get(field) or '')) if label.strip()}
        hypotheses.update(self.canonical(label) for label in architecture_hypotheses)
        if reference.get('reference_architecture_status') in {'reference_supported', 'competing_reference_architectures'}:
            hypotheses.add(self.canonical(reference.get('reference_architecture_family', '')))
            hypotheses.add(self.canonical(reference.get('reference_competing_family', '')))
        hypotheses.discard('')
        eligible = defaultdict(list)
        plausible = set()
        native_names = {hit['short_name'].casefold() for hit in hits}
        for index, matches in diagnostic.items():
            rule, key, parents, _ = self.rules[index]
            required_repeats = [name.casefold() for name in rule.get('required_cdd_repeat_indices', ())]
            if (not complete_architecture(rule, observations, counts, row['length'])
                    or not all(repeat in native_names for repeat in required_repeats)
                    or (rule['id'] == 'actin_conventional' and any(re.search(r'arp\d', name) for name in native_names))):
                continue
            plausible.add(key)
            broad_parent = any(self.canonical(parent) in hypotheses and key in {self.canonical(child) for child in children}
                               for parent, children in ANCESTORS.items())
            review_only = any(rule.get(flag) for flag in ('no_auto_promotion', 'user_inspection_required', 'candidate_rescue_only'))
            if not review_only and (key in hypotheses or parents & hypotheses or broad_parent or rule.get('allow_diagnostic_dispatch')):
                eligible[key].append((rule, matches))
        if not plausible:
            return 'diagnostic_hit_without_complete_architecture', [], None
        broad = {self.canonical(parent) for parent in BROAD_LABELS}
        specific = plausible - broad
        # A configured parent can coexist with its descendants. Other co-matches
        # remain conflicts, including a matched rule outside the dispatch scope.
        for parent, children in ANCESTORS.items():
            if specific & {self.canonical(child) for child in children}:
                plausible.discard(self.canonical(parent))
        candidates = sorted(plausible)
        if len(candidates) > 1:
            return 'competing_cdd_supported_families', candidates, None
        key = candidates[0]
        if key in broad:
            return 'broad_family_evidence_only', candidates, None
        if key not in eligible:
            return 'diagnostic_family_requires_review', candidates, None
        rules = eligible[key]
        family = rules[0][0]['family']
        hit_records = {(hit['accession'], hit['short_name'], hit['start'], hit['end'])
                       for _, matches in rules for hit in matches}
        detail = dict(family=family, rules=sorted({rule['id'] for rule, _ in rules}),
                      models=sorted(hit_records), source=SIGNATURE_SOURCE)
        return 'uniquely_resolved_by_cdd', candidates, detail
