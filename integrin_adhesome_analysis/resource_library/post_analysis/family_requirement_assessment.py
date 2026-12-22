"""Evaluate configured requirements against bounded, locally traceable evidence."""

from collections import Counter, defaultdict
import re

from family_requirement_policy import (ABSENT, ALPHA, ALTERNATIVE, APPLICABLE, BETA_DISTAL, BETA_PROXIMAL, CATALYTIC,
    CONFLICT, ELIGIBILITY, NA, OBSERVED, PARTIAL, PENDING, PRESCREEN, SUPPORTED, TAIL_RULES, UNRESOLVED,
    applicability, architecture_metadata, logical_value, model, physical_loci, resolve, select_multiplicity)


ALPHA_MOTIF = {"MOTIF_E48A4D05278A"}
BETA_MOTIFS = {"MOTIF_77D93F85C286", "MOTIF_37C92A9075E1", "MOTIF_4CAAAD46EFA6"}
ALPHA_PATTERN = re.compile(r"G[FY][FY][ACDEFGHIKLMNPQRSTVWY][RK]")
PROXIMAL_PATTERN = re.compile(r"NP.[YF]")
DISTAL_PATTERN = re.compile(r"N..[YF]")
# Ordered groups are restricted to the specified matched domain, and remain sequence prescreens.
CATALYTIC_PATTERNS = {
    "SIG_EPK": ({"pf00069", "pf07714", "pkinase", "s_tkc", "tyrkc"}, (r"[VIL][AVIL]K", r"H[RY]D", r"D[FLY]G"), 160),
    "SIG_GTP": ({"pf00071", "pf00025", "ras", "rho", "rab", "arf"}, (r"G....GK[ST]", r"D..G", r"[NT]K.D"), 140),
    "SIG_PTP": ({"pf00102", "ptpc", "y_phosphatase"}, (r"WPD", r"HC.....R"), 100),
    "SIG_PPP": ({"pf00149", "mpp", "pp2ac"}, (r"GD.HG", r"GD.VDRG", r"GNHE"), 130),
    "SIG_PLDCAT": ({"pf00614", "pld"}, (r"H.K....D",), 0),
}
TOPOLOGY_MODULES = {"single tm", "single transmembrane helix", "transmembrane helix",
                    "cytoplasmic tail", "cytosolic tail", "signal peptide"}
DOMAIN_SELECTORS = set().union(*(config[0] for config in CATALYTIC_PATTERNS.values()))


def topology_summary(topology):
    if not topology:
        return None
    intervals = {label: [(m.start() + 1, m.end()) for m in re.finditer(symbol + "+", topology)]
                 for label, symbol in (("tm", "M"), ("inside", "I"), ("outside", "O"),
                                       ("signal_region", "S"), ("beta_barrel", "B"))}
    last = intervals["tm"][-1][1] if intervals["tm"] else None
    tail = bool(last and topology[last:] and set(topology[last:]) == {"I"})
    return intervals | {"cytosolic_tail": tail, "last_helix_end": last}


def tail_features(node, protein, sequence, topology, motif_refs, settings):
    family = node["putative_audited_family"].casefold()
    if family not in {"integrin alpha", "integrin beta"} or not topology:
        return {}
    t = topology_summary(topology)
    if len(t["tm"]) != 1 or not t["cytosolic_tail"]:
        return {}
    helix_end = t["last_helix_end"]
    features = defaultdict(list)

    def add(rule, match, state, note, offset=0):
        a, b = offset + match.start() + 1, offset + match.end()
        peptide = sequence[a-1:b]
        references = motif_refs.get((protein, rule, a, b), [])
        record = dict(state=state, evidence_type="sequence_topology", mechanism=rule, start=a, end=b,
                      peptide=peptide, source="candidate FASTA + exact sequence DeepTMHMM",
                      region="post-TM cytosolic tail", note=note, returned_motif_refs=references,
                      resolution="TOPOLOGY_SUPPORTED_COMPONENT", phosphorylation_observed=False)
        if any(r["tier"] == "context_conflict" for r in references):
            features[rule].append(record | {"state": CONFLICT, "note": "Source reports a locus-specific contradiction"})
        features[rule].append(record)

    tail = sequence[helix_end:]
    if family == "integrin alpha" and node["Network_role"] == "ITGA":
        limit = settings["alpha_juxtamembrane_max_offset"]
        for match in ALPHA_PATTERN.finditer(tail):
            if match.start() >= limit:
                continue
            state = SUPPORTED if match[0] == "GFFKR" else ALTERNATIVE
            add(ALPHA, match, state, f"Audited ITGA; cytosolic membrane-proximal offset {match.start()+1}", helix_end)
    if family == "integrin beta" and node["Network_role"] == "ITGB":
        proximal = PROXIMAL_PATTERN.search(tail)
        if proximal is not None:
            state = ALTERNATIVE if proximal[0].endswith("F") else SUPPORTED
            add(BETA_PROXIMAL, proximal, state, "First NPxY/F in verified cytosolic tail", helix_end)
        for distal in DISTAL_PATTERN.finditer(tail):
            if proximal and distal.start() < proximal.end():
                continue
            spacer = tail[proximal.end():distal.start()] if proximal else ""
            ordered = bool(proximal and len(spacer) <= settings["distal_st_max_spacing"] and re.search("[ST]", spacer))
            state = ((ALTERNATIVE if distal[0].endswith("F") or distal[0][1] != "P" else SUPPORTED)
                     if ordered else PRESCREEN)
            add(BETA_DISTAL, distal, state,
                "Distinct distal site and S/T-containing spacer" if ordered else "Proximal order or S/T spacer unresolved",
                helix_end)
    return dict(features)


def tail_reference_lookup(index, nodes, sequences, topologies):
    """Resolve motif references on the main thread before parallel candidate work."""
    refs = defaultdict(list)
    for protein, node in nodes.items():
        role = node["Network_role"]
        if role not in {"ITGA", "ITGB"} or protein not in topologies or protein not in sequences:
            continue
        expected = [(ALPHA, ALPHA_PATTERN, ALPHA_MOTIF)] if role == "ITGA" else [
            (BETA_PROXIMAL, PROXIMAL_PATTERN, BETA_MOTIFS), (BETA_DISTAL, DISTAL_PATTERN, BETA_MOTIFS)]
        for rule, pattern, ids in expected:
            for match in pattern.finditer(sequences[protein]):
                a, b = match.start() + 1, match.end()
                refs[protein, rule, a, b] = index.evidence(protein, ids, a, b)
    return refs


def selected_model_records(rule, domains):
    selectors = set(rule.pfam + rule.cdd)
    return [d for d in domains if selectors.intersection(d["aliases"])]


def expression_result(rule, hits, node):
    grouped = physical_loci(hits)
    disjoint, enough = select_multiplicity(grouped, rule.minimum)
    selected = [d for group in disjoint for d in group]
    explicit = rule.expression
    if explicit["operator"] in {"ANY_OF", "AT_LEAST_N"} and set(explicit.get("selectors", [])) == set(rule.pfam + rule.cdd):
        return enough, selected
    facts = {alias: True for d in selected for alias in d["aliases"]}
    terms = [term for term in explicit.get("selectors", []) if isinstance(term, str)]
    by_term = {term: [d for d in selected if term in d["aliases"]] for term in terms}
    if terms and all(by_term.values()):
        if explicit["operator"] == "ORDERED":
            previous_end = 0
            for term in terms:
                candidates = [d for d in by_term[term] if d["start"] > previous_end]
                if not candidates:
                    facts["ORDERED"] = False
                    break
                previous_end = min(d["end"] for d in candidates)
            else:
                facts["ORDERED"] = True
        if explicit["operator"] in {"SAME_REGION", "SAME_DOMAIN"}:
            facts[explicit["operator"]] = any(
                all(any(max(d["start"], c["start"]) <= min(d["end"], c["end"]) for d in by_term[term])
                    for term in terms) for c in selected
            )
    return logical_value(explicit, facts, architecture_metadata(node["putative_audited_family"]), node["Network_role"]), selected


def module_observations(rule, node, domains, topology):
    hits = selected_model_records(rule, domains)
    scope = model(rule.feature)
    if scope in TOPOLOGY_MODULES and topology:
        summary = topology_summary(topology)
        if scope in {"cytoplasmic tail", "cytosolic tail"}:
            if summary["cytosolic_tail"]:
                return [dict(state=OBSERVED, start=summary["last_helix_end"]+1, end=len(topology),
                             source="sequence-verified DeepTMHMM", resolution="TOPOLOGY_SUPPORTED_COMPONENT",
                             mechanism=rule.identifier)]
        else:
            intervals = summary["signal_region"] if scope == "signal peptide" else summary["tm"]
            single = scope.startswith("single")
            if intervals and (not single or len(intervals) == 1):
                return [dict(state=OBSERVED, start=a, end=b, source="sequence-verified DeepTMHMM",
                             resolution="TOPOLOGY_SUPPORTED_COMPONENT", mechanism=rule.identifier) for a, b in intervals]
            if single and len(intervals) > 1:
                return [dict(state=CONFLICT, source="sequence-verified DeepTMHMM", resolution="TOPOLOGY_SUPPORTED_COMPONENT",
                             mechanism=rule.identifier, note="Multiple predicted transmembrane helices conflict with a single-pass requirement",
                             tm_intervals=intervals)]
            if not intervals:
                return [dict(state=ABSENT, source="sequence-verified DeepTMHMM", resolution="TOPOLOGY_SUPPORTED_COMPONENT",
                             mechanism=rule.identifier, note="Configured topology feature not recovered in the saved prediction")]
        return []
    met, selected = expression_result(rule, hits, node)
    specific_loci = [r for r in selected if r["resolution"] == "COMPONENT_SPECIFIC_MODEL"]
    _, fully_resolved = select_multiplicity(physical_loci(specific_loci), rule.minimum)
    state = OBSERVED if met and fully_resolved else PARTIAL
    return [r | dict(state=state if r["state"] == OBSERVED else r["state"], mechanism=rule.identifier,
                     counts_toward_distinct_locus=r in selected)
            for r in hits]


def catalytic_prescreen(signature, seq, domains):
    config = CATALYTIC_PATTERNS.get(signature)
    if not config:
        return []
    selectors, patterns, window = config
    observations = []
    for group in physical_loci([d for d in domains if selectors.intersection(d["aliases"])
                                and d["resolution"] == "COMPONENT_SPECIFIC_MODEL"]):
        for record in group:
            a, b = record["start"], record["end"]
            region = seq[a-1:b]
            if signature == "SIG_PLDCAT":
                # Each verified HKD-domain locus contributes a prescreen; the second fold must be independently located.
                match = re.search(patterns[0], region)
            else:
                pattern = (r".{0," + str(window) + r"}?").join(f"({part})" for part in patterns)
                match = re.search(pattern, region)
            if match:
                observations.append(dict(state=PRESCREEN, start=a+match.start(), end=a+match.end()-1,
                    domain_interval=[a,b], source=record["source"], mechanism=signature,
                    peptide=match[0], resolution="REGIONAL_SEQUENCE_SUPPORT",
                    note="Ordered residues within the mapped domain; homologous catalytic positions remain to be verified"))
    return observations


def assess(rule, node, target, domain, sequence, topology, tails, legacy, catalysis, anchored):
    protein = node["protein_id"]
    scoped_legacy = set(target["existing_candidate_rule_ids"].split(";"))
    observations = []
    if rule.kind == "expected_module":
        observations.extend(module_observations(rule, node, domain, topology))
    if rule.kind == "functional_interface_review":
        observations.extend(r | {"note": "Candidate-scoped domain component; interface resolution remains independent"}
                            for rid in rule.legacy if rid in scoped_legacy
                            for r in catalysis.get((protein, rid), [])
                            if r.get("evidence_type") == "saved_domain_component")
    if rule.kind == "functional_signature":
        if rule.signature == "SIG_ITGA":
            observations.extend(tails.get(ALPHA, []))
        elif rule.signature == "SIG_ITGB":
            proximal = tails.get(BETA_PROXIMAL, [])
            distal = tails.get(BETA_DISTAL, [])
            combined = {k: resolve(rows)[0] for k, rows in ((BETA_PROXIMAL, proximal), (BETA_DISTAL, distal))}
            complete = all(state in {SUPPORTED, ALTERNATIVE} for state in combined.values())
            for observation in proximal + distal:
                observations.append(observation if complete or observation["state"] == CONFLICT else
                                    observation | dict(state=PARTIAL, note="Only part of the ordered beta-tail signature resolved"))
        reused = [row for rid in rule.legacy if rid in scoped_legacy
                  for row in legacy.get((protein, rid), []) + catalysis.get((protein, rid), [])
                  + anchored.get((protein, rid), [])]
        for row in reused:
            if row.get("evidence_type") == "saved_domain_component":
                continue
            # Legacy loci may resolve an exact endpoint feature. Composite signatures keep component credit.
            if row["mechanism"] in TAIL_RULES and tails.get(row["mechanism"]):
                if row["state"] != CONFLICT:
                    continue
            state = row["state"] if rule.signature == "SIG_ITGA" or row["state"] == CONFLICT else PARTIAL
            if rule.signature in CATALYTIC and row["state"] != CONFLICT:
                state = PRESCREEN
            observations.append(row | {"state": state, "legacy_observation_state": row["state"]})
        if rule.signature in CATALYTIC:
            observations.extend(catalytic_prescreen(rule.signature, sequence, domain))
    positive = any(r["state"] in {SUPPORTED, ALTERNATIVE, OBSERVED, PARTIAL, PRESCREEN} for r in observations)
    applicable, reason = applicability(rule, node, positive)
    expr = rule.expression
    if expr["operator"] == "CONDITIONAL_ON_ROLE" and expr["role"] != node["Network_role"]:
        applicable, reason = NA, "Requirement role condition is not met"
    if expr["operator"] == "CONDITIONAL_ON_ARCHITECTURE" and expr["architecture"] not in architecture_metadata(node["putative_audited_family"]):
        applicable, reason = UNRESOLVED, "Configured architecture condition has not been established"
    if applicable != APPLICABLE:
        state, score = applicable, None
    else:
        state, score = resolve(observations)
    if not observations and rule.kind == "expected_module" and not (rule.cdd or rule.pfam or model(rule.feature) in TOPOLOGY_MODULES):
        reason += ". Detector mapping is pending"
    return dict(protein_id=protein, family_id=rule.family_id, orthogroup=node["Orthogroup"],
                requirement_id=rule.identifier, component=rule.component, requirement_type=rule.kind,
                signature_id=rule.signature, expected_feature=rule.feature,
                requirement_applicability=applicable, applicability_reason=reason, assessment_state=state,
                observed_support_score=score, scoring_resolution=state, requirement_weight=1.0,
                observation_count=len(observations), legacy_applicability=target["applicability"],
                legacy_assessment_state=target["assessment_state"], legacy_scoring_eligible=target["scoring_eligible"],
                **ELIGIBILITY), observations

