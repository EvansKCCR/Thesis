"""Evidence requirements for the final names exported by the architecture audit."""

from collections import Counter
import json
import re

from architecture_assessment import HIT
from architecture_cdd_resolution import CDDResolver, specific_hits
from architecture_inventory import ordered_locations
from family_identity import observed_text
from stage2_resolution import BROAD_LABELS


def located_models(value, length):
    hits = ((hit[1].strip(), int(hit[2]), int(hit[3])) for hit in HIT.finditer(observed_text(value)))
    return sorted(((name, start, end) for name, start, end in hits if 1 <= start <= end <= length),
                  key=lambda hit: (hit[1], hit[2], hit[0]))


def count_intervals(hits):
    """Count distinct model footprints without treating overlapping repeat hits as copies."""
    counts = Counter()
    footprints = {}
    for name, start, end in hits:
        ranges = footprints.setdefault(name, [])
        if any(min(end, right) - max(start, left) + 1 >= 0.5 * min(end - start + 1, right - left + 1)
               for left, right in ranges):
            continue
        ranges.append((start, end))
        counts[name] += 1
    return counts


def ordered_cdd(hits, patterns):
    position = 0
    for pattern in patterns:
        position = next((start for name, start, _ in hits if start > position and pattern.fullmatch(name)), None)
        if position is None:
            return False
    return True


def family_name(family):
    label = family.replace('_', ' ')
    if family.casefold() in {'adf_cofilin', 'cofilin'}:
        return 'Putative ADF/cofilin family protein'
    if label.endswith(' like'):
        return f'Putative {label[:-5]}-like protein'
    if label.endswith(' family'):
        return f'Putative {label} protein'
    return f'Putative {label} family protein'


class NamingPolicy:
    def __init__(self, configuration, identity_rules, canonical):
        if configuration.get('schema_version') != '1.0':
            raise ValueError('Architecture final naming policy requires schema version 1.0')
        self.canonical = canonical
        self.shared = re.compile(configuration['shared_cdd_models'], re.I)
        self.overrides = {canonical(key): re.compile(pattern, re.I)
                          for key, pattern in configuration['diagnostic_overrides'].items()}
        self.identity = {rule['id']: (canonical(rule['family']), re.compile(rule['specific_cdd_pattern'], re.I))
                         for rule in identity_rules if rule.get('specific_cdd_pattern')}
        self.cdd_resolver = CDDResolver(identity_rules, canonical, self.shared, self.overrides)
        self.literature_families = set()
        self.literature_sources = {}
        self.corrections = []
        self.fallback = {}
        for rule in configuration['reviewed_corrections']:
            scope, role = rule['scope'], rule['role']
            if (scope not in {'specific_family', 'broad_family', 'region_only'}
                    or role not in {'adhesome_family', 'alternate_family', 'review_only'}
                    or not (rule.get('pfam_min') or rule.get('cdd_order') or rule.get('cdd_coverage'))):
                raise ValueError(f"Invalid reviewed architecture correction: {rule['id']}")
            families = {canonical(family) for family in rule['from_families']}
            order = tuple(re.compile(pattern, re.I) for pattern in rule.get('cdd_order', ()))
            coverage = rule.get('cdd_coverage')
            fraction = (re.compile(coverage['pattern'], re.I), coverage['minimum_fraction']) if coverage else None
            self.corrections.append((rule, families, order, fraction))
        for row in configuration['domain_only_fallbacks']:
            for key in row['families']:
                self.fallback[canonical(key)] = (set(row['pfam_any']), row['name'])

    def set_literature_families(self, reference_rows):
        self.literature_families = {self.canonical(row['family']) for row in reference_rows
                                    if row.get('role') == 'assignment' and row.get('literature_url')}
        sources = {}
        for row in reference_rows:
            if row.get('role') == 'assignment' and row.get('literature_url'):
                sources.setdefault(self.canonical(row['family']), set()).add(row['literature_url'])
        self.literature_sources = {family: ';'.join(sorted(urls)) for family, urls in sources.items()}

    def correction(self, row, stage2, reference_family, pfam, cdd):
        for rule, families, order, coverage in self.corrections:
            if stage2 not in families or (rule.get('protein_ids') and row['protein_id'] not in rule['protein_ids']):
                continue
            if row['length'] < rule.get('minimum_length', 0):
                continue
            if rule.get('reference_family') and reference_family != self.canonical(rule['reference_family']):
                continue
            if any(pfam[key] < minimum for key, minimum in rule.get('pfam_min', {}).items()):
                continue
            if not ordered_cdd(cdd, order):
                continue
            if coverage and not any(coverage[0].fullmatch(model) and (end - start + 1) / row['length'] >= coverage[1]
                                    for model, start, end in cdd):
                continue
            return rule
        return None

    def diagnostic_models(self, row, stage2, cdd, trace):
        rule_id = row.get('identity_rule', '')
        identity = self.identity.get(rule_id)
        if (str(row.get('family_specific_CDD_support', '')).casefold() not in {'true', '1'}
                or not trace.get('complete_family_gate') or not identity or identity[0] != stage2
                or rule_id not in trace.get('matched_rule_ids', ())
                or rule_id not in trace.get('diagnostic_rule_ids', ())):
            return []
        pattern = self.overrides.get(stage2, identity[1])
        return sorted({name for name, _, _ in cdd if pattern.search(name) and not self.shared.fullmatch(name)})

    def adjudicate(self, row, evidence, reference=None, cdd_records=()):
        use_legacy_proposals = reference is None
        reference = reference or {}
        stage2_name = row['putative_audited_family']
        stage2 = self.canonical(stage2_name)
        ref_name = reference.get('reference_architecture_family', '')
        proposed = self.canonical(ref_name)
        status = reference.get('reference_architecture_status', '')
        flags = evidence['architecture_review_flags']
        if evidence['invalid_domain_coordinates']:
            flags.append('invalid_domain_coordinates')
        if use_legacy_proposals and evidence['architecture_rule_status'] == 'competing_family_rules':
            flags.append('competing_family_rules')
        if status in {'competing_reference_architectures', 'comparison_family_match'}:
            flags.append(status)
        discordant = bool(stage2 and proposed and stage2 != proposed
                          and status in {'reference_supported', 'comparison_family_match'})
        if discordant:
            flags.append('discordant_stage2_and_reference_family')
        length = row['length']
        pfam_hits = located_models(row['Pfam_architecture'], length)
        pfam = count_intervals(pfam_hits)
        cdd = located_models(row['NCBI_CDD_architecture'], length)
        trace = json.loads(row.get('identity_gate_trace') or '{}')
        level = row.get('family_support_level', '')
        ambiguous = (level == 'ambiguous' or row.get('protein_name_scope') == 'ambiguous_family'
                     or 'COMPETING_FAMILY' in trace.get('reason_codes', [])
                     or 'competing_family_rules' in flags)
        rejected = re.search(r'exclu|negative|reject', row.get('family_decision', ''), re.I)
        valid = not evidence['invalid_domain_coordinates'] and not rejected
        correction = self.correction(row, stage2, proposed, pfam, cdd) if valid else None
        reference_discriminates = status == 'reference_supported' and bool(reference.get('reference_competing_family'))
        pfam_rules = self.cdd_resolver.complete_pfam_architectures(pfam_hits, length) if valid else {}
        pfam_candidates = sorted(set(pfam_rules) & self.literature_families)
        pfam_status = ('unique_complete_literature_supported_pfam_architecture' if len(pfam_candidates) == 1 else
                       'competing_complete_literature_supported_pfam_architectures' if len(pfam_candidates) > 1 else
                       'complete_pfam_architecture_without_literature_reference' if pfam_rules else
                       'no_complete_pfam_architecture')
        cdd_status, cdd_candidates, cdd_call = 'not_evaluated', [], None
        native_hits = []
        if valid and not correction:
            native_hits = specific_hits(cdd_records, length)
            cdd_status, cdd_candidates, cdd_call = self.cdd_resolver.resolve(
                row, pfam_hits, cdd_records, native_hits, reference,
                architecture_hypotheses=self.literature_families)
        cdd_reference_conflict = False
        if cdd_call:
            cdd_family = self.canonical(cdd_call['family'])
            if status == 'reference_supported' and proposed and cdd_family != proposed:
                cdd_reference_conflict = True
            elif status == 'competing_reference_architectures':
                competing = self.canonical(reference.get('reference_competing_family', ''))
                cdd_reference_conflict = cdd_family not in {proposed, competing}
            if cdd_reference_conflict:
                flags.append('cdd_reference_family_conflict')
                cdd_status = 'cdd_reference_conflict'
        cdd_competing = cdd_status == 'competing_cdd_supported_families'
        if cdd_competing:
            flags.append('competing_cdd_supported_families')
        cdd_outside_scope = (cdd_status == 'diagnostic_family_requires_review' and cdd_candidates[0] != stage2)
        if cdd_outside_scope:
            flags.append('diagnostic_cdd_alternative_requires_review')
        # A legacy trace remains readable for exports without typed CDD records.
        # With a typed return, its category and accession are authoritative.
        trace_hits = ([(hit['short_name'], hit['start'], hit['end']) for hit in native_hits]
                      if cdd_records else cdd)
        diagnostic = self.diagnostic_models(row, stage2, trace_hits, trace) if valid and stage2 and not correction else []

        family, protein, scope, role = '', '', 'unresolved', 'review_only'
        decision, reason, rule_id, source, region = 'unresolved', 'No supported final family identity', '', '', ''
        if correction:
            family, protein, scope, role = (correction[key] for key in ('family', 'name', 'scope', 'role'))
            if scope == 'region_only':
                region, family = family, ''
            decision, reason, rule_id, source = ('reviewed_architecture_correction', correction['basis'],
                                                  correction['id'], correction['source'])
        elif (cdd_call and not cdd_reference_conflict
              and (stage2 or (row['grade'] == 'D' and row['family_decision'] == 'architecture_gate_failed'))):
            family = cdd_call['family']
            protein, scope, role = family_name(family), 'specific_family', 'adhesome_family'
            models = ', '.join(f'{name} ({accession})' for accession, name in
                               sorted({(model[0], model[1]) for model in cdd_call['models']}))
            decision, reason, rule_id, source = ('architecture_cdd_specific_resolution',
                f'Complete observed core plus uniquely diagnostic CDD model: {models}',
                ';'.join(cdd_call['rules']), cdd_call['source'])
        elif valid and not discordant and not ambiguous and level == 'broad_supported' and stage2_name in BROAD_LABELS:
            broad_gate = trace.get('broad_gate') or {}
            if broad_gate.get('passed') or trace.get('complete_family_gate'):
                family, protein, scope, role = stage2_name, f'Putative {BROAD_LABELS[stage2_name]}', 'broad_family', 'adhesome_family'
                decision, reason = 'supported_broad_family', 'Saved complete broad family architecture'
        elif (valid and stage2 and not discordant and not ambiguous and not cdd_competing and not cdd_reference_conflict
              and not cdd_outside_scope
              and level == 'specific_supported'
              and status != 'competing_reference_architectures'
              and (diagnostic or (reference_discriminates and stage2 == proposed))):
            family, scope, role = stage2_name, 'specific_family', 'adhesome_family'
            protein = reference.get('reference_protein_name') if stage2 == proposed and reference_discriminates else family_name(family)
            if diagnostic:
                decision, reason, rule_id = 'family_specific_evidence_retained', f"Observed diagnostic CDD: {', '.join(diagnostic)}", row['identity_rule']
            else:
                decision, reason = 'architecture_corroborates_stage2', 'Discriminating reference architecture supports the Stage 2 family'
                source = reference.get('reference_literature_url', '')
        elif (valid and not stage2 and not ambiguous and not flags and reference_discriminates
              and row['grade'] == 'D' and row['family_decision'] == 'architecture_gate_failed'):
            family, protein, scope, role = ref_name, reference['reference_protein_name'], 'specific_family', 'adhesome_family'
            decision, reason = 'architecture_supported_putative_family', 'Discriminating reference architecture supports a new family call'
            source = reference.get('reference_literature_url', '')

        literature_family = proposed if valid and status == 'reference_supported' and proposed else ''
        pfam_family = pfam_candidates[0] if len(pfam_candidates) == 1 else ''
        pfam_reference_conflict = bool(literature_family and pfam_candidates and literature_family not in pfam_candidates)
        if pfam_reference_conflict:
            flags.append('literature_reference_overrides_conflicting_pfam_identity_rules')
        if correction:
            pass
        elif literature_family:
            family = ref_name
            protein = reference['reference_protein_name']
            scope, role = 'specific_family', 'adhesome_family'
            decision = 'literature_supported_architecture_assignment'
            reason = 'Unique literature-linked reference architecture; prioritized over CDD and Pfam-only evidence'
            if pfam_reference_conflict:
                reason += '; a conflicting Pfam identity-rule match is recorded for review'
            source = reference.get('reference_literature_url', '')
            rule_id = ';'.join(pfam_rules.get(literature_family, ()))
        elif (cdd_call and not cdd_reference_conflict
              and (stage2 or pfam_rules or (row['grade'] == 'D' and row['family_decision'] == 'architecture_gate_failed'))):
            family = cdd_call['family']
            protein, scope, role = family_name(family), 'specific_family', 'adhesome_family'
            models = ', '.join(f'{name} ({accession})' for accession, name in
                               sorted({(model[0], model[1]) for model in cdd_call['models']}))
            decision, reason, rule_id, source = ('architecture_cdd_specific_resolution',
                f'Family-compatible architecture plus uniquely diagnostic CDD model: {models}',
                ';'.join(cdd_call['rules']), cdd_call['source'])
        elif (pfam_family and not cdd_candidates and status != 'competing_reference_architectures'
              and cdd_status not in {'competing_cdd_supported_families', 'diagnostic_family_requires_review'}):
            family = pfam_family
            protein, scope, role = family_name(family), 'specific_family', 'adhesome_family'
            decision = 'complete_pfam_literature_supported_assignment'
            reason = 'Complete ordered multi-domain Pfam architecture matches a family identity rule with a curated literature reference'
            rule_id = ';'.join(pfam_rules[family])
            source = self.literature_sources.get(pfam_family, '')
        elif decision == 'unresolved' and (stage2 or proposed or evidence['architecture_proposed_family']):
            reason = ('CDD and reference architectures conflict' if cdd_reference_conflict else
                      'A diagnostic CDD alternative needs family review' if cdd_outside_scope else
                      'Stage 2 and reference architectures conflict' if discordant else 'Competing family hypotheses remain unresolved'
                      if ambiguous or cdd_competing or status == 'competing_reference_architectures' else
                      'Family-specific evidence is insufficient for the saved name')
            if stage2:
                flags.append('specific_name_withheld')
                models, display = self.fallback.get(stage2, (set(), ''))
                if valid and models.intersection(pfam):
                    protein, scope, decision = display, 'domain_only', 'domain_only_annotation'
                else:
                    decision = 'stage2_name_withheld'
            else:
                decision = 'architecture_proposal_for_review'
        if family and not protein:
            protein = family_name(family)
        evidence['architecture_review_flags'] = ';'.join(dict.fromkeys(flags))
        return dict(row, **evidence, **reference, final_audited_family=family, final_protein_name=protein,
                    final_annotation_scope=scope, final_assignment_role=role, architecture_audit_decision=decision,
                    architecture_naming_basis=reason, architecture_naming_rule=rule_id,
                    architecture_naming_source=source, architecture_reviewed_region_family=region,
                    architecture_cdd_status=cdd_status, architecture_cdd_candidate_families=';'.join(cdd_candidates),
                    architecture_cdd_models=json.dumps(cdd_call['models'], separators=(',', ':')) if cdd_call else '',
                    architecture_pfam_status=pfam_status,
                    architecture_pfam_candidate_families=';'.join(pfam_candidates),
                    architecture_pfam_architecture_candidates=';'.join(sorted(pfam_rules)),
                    architecture_pfam_rules=';'.join(pfam_rules.get(pfam_family, ())) if pfam_family else '',
                    architecture_pfam_architecture_rules=';'.join(
                        f'{family}:{",".join(rule_ids)}' for family, rule_ids in sorted(pfam_rules.items())),
                    architecture_family_evidence_priority=('reviewed_correction' if decision == 'reviewed_architecture_correction' else
                        'literature_reference' if decision in {'literature_supported_architecture_assignment',
                            'architecture_corroborates_stage2', 'architecture_supported_putative_family'} else
                        'specific_CDD' if decision in {'architecture_cdd_specific_resolution',
                            'family_specific_evidence_retained'} else
                        'complete_Pfam_architecture_plus_literature' if decision == 'complete_pfam_literature_supported_assignment' else
                        'not_resolved'))


def _architecture_signature(value):
    return [part.split(':', 1)[0].strip() for part in str(value or '').split(';')
            if part and ':' in part]


def _is_subsequence(short, long):
    if not short or len(short) >= len(long):
        return False
    position = 0
    for item in long:
        if position < len(short) and short[position] == item:
            position += 1
    return position == len(short)


def _family_display(family):
    return re.sub(r'\s+', ' ', str(family).replace('_like', '-like').replace('_', ' ')).strip()


def apply_orthogroup_context(rows, configuration=None, domain_groups=None, canonical=None):
    """Label full-length fusions and supported fragment candidates using OG peers.

    This only adds a contextual name when at least two independently annotated
    same-family peers from distinct species establish the orthogroup pattern.
    It keeps the canonical family in final_audited_family and records the
    qualified variant label separately so benchmarks remain ontology-compatible.
    """
    configuration = configuration or {}
    canonical = canonical or (lambda value: str(value or '').strip().casefold())
    context = configuration.get('orthogroup_context', {})
    min_peer_count = int(context.get('minimum_supported_peer_members', 2))
    min_peer_species = int(context.get('minimum_supported_peer_species', 2))
    fragment_length_fraction = float(context.get('fragment_max_length_fraction', 0.8))
    label_domain_limit = int(context.get('maximum_domains_in_variant_label', 3))
    model_labels = {model: group for group, models in (domain_groups or {}).items() for model in models}

    def feature_name(group):
        label = model_labels.get(group, group)
        readable = {'CH': 'calponin-homology (CH) domain', 'SH3': 'SH3 domain', 'SH2': 'SH2 domain',
                    'LIM': 'LIM domain', 'FERM': 'FERM domain', 'PH': 'PH domain',
                    'PDZ': 'PDZ domain', 'SPEC': 'spectrin-repeat domain', 'SPECTRIN': 'spectrin-repeat domain',
                    'ANK': 'ankyrin-repeat domain', 'WD40': 'WD40-repeat domain', 'EF_HAND': 'EF-hand domain'}
        if label in readable:
            return readable[label]
        if re.fullmatch(r'PF\d{5}', label, re.I):
            return f'{label} domain'
        return f'{label.replace("_", " ")} domain'
    groups = {}
    for index, row in enumerate(rows):
        group = str(row.get('Orthology_Orthogroup') or '').strip()
        if group:
            groups.setdefault(group, []).append(index)
        row.setdefault('architecture_context_family_label', '')
        row.setdefault('architecture_context_status', 'not_evaluated_no_orthogroup')
        row.setdefault('architecture_context_feature_domains', '')
        row.setdefault('architecture_context_peer_count', 0)
        row.setdefault('architecture_context_evidence', '')

    strong_decisions = {'reviewed_architecture_correction', 'literature_supported_architecture_assignment',
                        'architecture_cdd_specific_resolution', 'complete_pfam_literature_supported_assignment',
                        'family_specific_evidence_retained', 'architecture_corroborates_stage2',
        'architecture_supported_putative_family'}
    for orthogroup, indices in groups.items():
        supported = {}
        for index in indices:
            row = rows[index]
            family = row.get('final_audited_family', '')
            if (family and row.get('architecture_audit_decision') in strong_decisions
                    and row.get('final_annotation_scope') == 'specific_family'
                    and row.get('final_assignment_role') == 'adhesome_family'):
                supported.setdefault(canonical(family), []).append(index)
        family_options = {family: peers for family, peers in supported.items()
                          if len(peers) >= min_peer_count and len({rows[i]['Specie'] for i in peers}) >= min_peer_species}
        # A fragment can inherit a family-level candidate only when exactly one
        # independently supported family is represented in its orthogroup.
        for index in indices:
            row = rows[index]
            if row['architecture_context_status'] == 'reviewed_inventory_variant' or not family_options:
                continue
            if row.get('final_audited_family') and row.get('final_annotation_scope') == 'specific_family':
                continue
            if (row.get('invalid_domain_coordinates')
                    or re.search(r'exclu|negative|reject', str(row.get('family_decision', '')), re.I)):
                continue
            observed = _architecture_signature(row.get('consolidated_architecture'))
            if not observed:
                continue
            matches = []
            for family, peers in family_options.items():
                peer_sigs = [(i, _architecture_signature(rows[i].get('consolidated_architecture'))) for i in peers]
                peer_sigs = [(i, sig) for i, sig in peer_sigs if sig]
                consistent = [(i, sig) for i, sig in peer_sigs if _is_subsequence(observed, sig)]
                if len(consistent) < min_peer_count or len({rows[i]['Specie'] for i, _ in consistent}) < min_peer_species:
                    continue
                peer_lengths = sorted(rows[i]['length'] for i, _ in consistent)
                median_length = peer_lengths[len(peer_lengths) // 2]
                if row['length'] >= fragment_length_fraction * median_length:
                    continue
                matches.append((family, peers, consistent))
            if len(matches) != 1:
                continue
            family, peers, consistent = matches[0]
            existing = canonical(row['final_audited_family'])
            if existing and existing != family:
                continue
            features = list(dict.fromkeys(observed))
            feature_text = ' + '.join(feature_name(feature) for feature in features[:label_domain_limit])
            display = _family_display(family)
            row.update(final_audited_family=family,
                       final_protein_name=f'Putative {feature_text}-containing {display} family candidate (fragment)',
                       final_annotation_scope='fragment_candidate', final_assignment_role='provisional_adhesome_family',
                       architecture_audit_decision='orthogroup_supported_fragment_candidate',
                       architecture_naming_basis='Observed domain architecture is an ordered subset of same-orthogroup, literature/sequence-supported family peers',
                       architecture_family_evidence_priority='orthogroup_context_candidate',
                       architecture_context_family_label=f'{feature_text}-containing {display} candidate',
                       architecture_context_status='orthogroup_supported_fragment_candidate',
                       architecture_context_feature_domains=';'.join(features),
                       architecture_context_peer_count=len(consistent),
                       architecture_context_evidence=';'.join(f"{rows[i]['Specie']}:{rows[i]['protein_id']}" for i, _ in consistent))

        # Group by a complete observed peer core. Ignore overlapping model names
        # that cannot represent separate loci and repeated calls to one locus.
        def located(row):
            return [hit for hit in located_models(row.get('consolidated_architecture'), row['length'])
                    if hit[0] in (domain_groups or {}) or re.fullmatch(r'PF\d{5}', hit[0])]

        def has_peers(peers):
            return len(peers) >= min_peer_count and len({rows[i]['Specie'] for i in peers}) >= min_peer_species

        if not family_options:
            continue
        hits_by_index = {i: located(rows[i]) for i in indices}
        profiles = {}
        for family, peers in family_options.items():
            for i in peers:
                core = tuple(hit[0] for hit in hits_by_index[i])
                if len(set(core)) >= 2 and ordered_locations(hits_by_index[i], core):
                    profiles.setdefault((family, core), []).append(i)
        profiles = {key: peers for key, peers in profiles.items() if has_peers(peers)}
        for index in indices:
            row = rows[index]
            if (row['architecture_context_status'] in {'reviewed_inventory_variant', 'orthogroup_supported_fragment_candidate'}
                    or row.get('invalid_domain_coordinates') or row['final_assignment_role'] == 'alternate_family'
                    or row['architecture_audit_decision'] == 'reviewed_architecture_correction'
                    or re.search(r'exclu|negative|reject', str(row.get('family_decision', '')), re.I)):
                continue
            hits = hits_by_index[index]
            compatible = []
            for (family, core), peer_ids in profiles.items():
                peers = [i for i in peer_ids if i != index]
                matches = ordered_locations(hits, core) if has_peers(peers) else []
                if matches:
                    compatible.append((family, core, peers, matches))
            if len({match[0] for match in compatible}) != 1:
                continue
            family, core, peers, matches = max(compatible, key=lambda match: (len(match[1]), len(match[2]), match[1]))
            existing = canonical(row['final_audited_family'])
            if existing and existing != family:
                continue
            extra_hits = [(name, start, end) for name, start, end in hits if name not in core
                          and all(end < left or start > right for _, left, right in matches)]
            features = list(dict.fromkeys(hit[0] for hit in extra_hits))
            if not features:
                continue
            feature_text = ' + '.join(feature_name(feature) for feature in features[:label_domain_limit])
            display = _family_display(family)
            label = f'{feature_text}-containing {display} family'
            already_specific = row['final_annotation_scope'] == 'specific_family'
            row.update(final_protein_name=f'Putative {label} protein',
                       architecture_context_family_label=label,
                       architecture_context_status=('orthogroup_supported_fusion_domain' if already_specific else
                                                    'orthogroup_divergent_family_candidate'),
                       architecture_context_feature_domains=';'.join(features),
                       architecture_context_peer_count=len(peers),
                       architecture_context_evidence=';'.join(f"{rows[i]['Specie']}:{rows[i]['protein_id']}" for i in peers),
                       architecture_divergent_peer_provenance=json.dumps(
                           {'core_locations': matches, 'extra_locations': extra_hits}, separators=(',', ':')))
            if not already_specific:
                row.update(final_audited_family=family, final_annotation_scope='divergent_family',
                           final_assignment_role='provisional_adhesome_family',
                           architecture_audit_decision='orthogroup_divergent_family_candidate',
                           architecture_naming_basis='Complete ordered core matches independently supported orthogroup members and a separate extra domain is observed',
                           architecture_family_evidence_priority='orthogroup_context_candidate')
    return rows
