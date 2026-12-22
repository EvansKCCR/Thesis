"""Reconcile the exact Atlas cohort and report assessment coverage and sensitivity."""

from collections import Counter, defaultdict
from itertools import groupby
import json
import math

from build_family_requirement_assessment import content, csv_out, json_out
from family_requirement_policy import (ABSENT, ALPHA, ALTERNATIVE, APPLICABLE, BASE_WEIGHTS, CLAIM, CLAIM_TEXT,
    CONFLICT, MIXED, NA, OBSERVED, PARTIAL, PENDING, PRESCREEN, SUPPORTED, UNRESOLVED, VERSION,
    node_score, resolve, tag, valid_score)
from family_requirement_projection import (ALIASES, EDGE_FILE, FEATURE_FILE, NODE_FILE, RETIRED_FIELDS,
                                           published_columns, published_row)
from family_requirement_sources import keyed, read_rows


FEATURE_KEY = ("Edge_ID", "Template_ID", "Endpoint", "protein_id", "Requirement")
PROVENANCE = "Traceable v1.1 requirement observations and exact local evidence crosswalk"
# Sequence-level pair signatures are relational features for blueprint hypotheses.
# Each inner list is one required complementary signature set; alternatives are ORed.
PAIR_SEQUENCE_RULES = {
    "ET001": [[("A","ITGA_FG_GAP"),("B","ITGB_BETA_I")]],
    "ET002": [[("A","ITGB_NPXY_PROX"),("B","TLN_FERM_F3")]],
    "ET003": [[("A","ITGB_NXXY_DIST"),("B","KINDLIN_FERM")]],
    "ET004": [[("A","TLN_VBS"),("B","VCL_HEAD")]],
    "ET005": [[("A","VCL_TAIL_ACTIN"),("B","ACTIN_FOLD")]],
    "ET006": [[("A","ACTN_CH1_CH2"),("B","ACTIN_FOLD")]],
    "ET007": [[("A","ILK_ANK"),("B","PINCH_LIM1")]],
    "ET008": [[("A","ILK_PSEUDOK"),("B","PARVIN_CH2")]],
    "ET009": [[("A","PINCH_LIM4"),("B","NCK_SH3_3")]],
    "ET010": [[("A","ITGB_TM_TAIL"),("B","ILK_PSEUDOK")]],
    "ET011": [[("A","ITGB_SYK_SITE"),("B","SYK_SH2_TANDEM")]],
    "ET012": [[("A","FAK_PY_SITE"),("B","SRC_SH2")],[ ("A","FAK_PRR"),("B","SRC_SH3") ]],
    "ET013": [[("A","FAK_FAT"),("B","PAX_LD")]],
    "ET014": [[("A","PAX_Y_SUB"),("B","SRC_KIN")]],
    "ET015": [[("A","PAX_LD"),("B","VCL_HEAD")]],
    "ET016": [[("A","PAX_LD"),("B","GIT_PAX_BD")]],
    "ET017": [[("A","GIT_SHD"),("B","PIX_GIT_BD")]],
    "ET018": [[("A","DOCK_DHR2"),("B","RHO_P_LOOP")]],
    "ET019": [[("A","PIX_DH_PH"),("B","RHO_P_LOOP")]],
    "ET020": [[("A","RHO_RHOA"),("B","ROCK_RBD")]],
    "ET021": [[("A","ROCK_KIN"),("B","MYOII_HEAVY")]],
    "ET022": [[("A","COFILIN_ADFH"),("B","ACTIN_FOLD")]],
    "ET023": [[("A","CORT_NTA_DDW"),("B","ARP2_ARP3")]],
    "ET024": [[("A","CORT_NTA_DDW"),("B","ARP2_ARP3")]],
    "ET025": [[("A","WASP_VCA"),("B","ARP2_ARP3")]],
    "ET026": [[("A","WASP_VCA"),("B","ARP2_ARP3")]],
    "ET027": [[("A","VASP_EVH2"),("B","ACTIN_FOLD")]],
    "ET028": [[("A","PIPK_TALIN_TAIL"),("B","TLN_PIP2")]],
    "ET029": [[("A","PI3K_P110"),("B","AKT_PH")]],
    "ET030": [[("A","GRB2_SH3"),("B","SOS_PRR")]],
    "ET031": [[("A","SOS_REM_CDC25"),("B","RAS_GTPASE")]],
    "ET032": [[("A","RAS_GTPASE"),("B","RAF_RBD")]],
    "ET034": [[("A","CALPAIN_CYS"),("B","TLN_CALPAIN_SITE")]],
    "ET035": [[("A","TENSIN_PTB"),("B","ITGB_NPXY_PROX")]],
    "ET036": [[("A","SRCIN1_PRO"),("B","SRC_FAMILY_REG")]],
    "ET037": [[("A","FAK_GRB2_PY"),("B","GRB2_SH2")]],
    "ET038": [[("A","SHC_PY"),("B","GRB2_SH2")]],
    "ET039": [[("A","ZASP_EXT_PDZ"),("B","ACTN_ZASP_INTERFACE")]],
    "ET040": [[("A","RAP1_SWITCH"),("B","RIAM_RA")]],
    "ET041": [[("A","RIAM_TLN_HELIX"),("B","TLN_RIAM_POCKET")]],
    "ET042": [[("A","PIK3R_ISH2"),("B","PI3K_ADAPTOR")]],
    "ET044": [[("A","PI3K_LIPID_CATALYSIS")]],
    "ET045": [[("A","PTEN_HCK"),("A","PTEN_LIPID_INTERFACE")]],
    "ET047": [[("B","PDPK1_PH")]],
    "ET048": [[("B","AKT_PH")]],
    "ET049": [[("B","AKT_PH")]],
    "ET050": [[("A","PDPK1_KIN"),("B","AKT_ACTIVATION_SITE")]],
    "ET051": [[("A","PDPK1_KIN"),("B","AKT_ACTIVATION_SITE")]],
    "ET053": [[("A","MTOR_RAPTOR"),("B","RAPTOR_ARCH")]],
    "ET054": [[("A","MTOR_ARCH"),("B","S6K_SITE")]],
    "ET055": [[("A","AKT_KIN"),("B","GSK3_SITE")]],
    "ET056": [[("A","ACTIN_ASSEMBLY")]],
    "ET057": [[("A","MYOII_MOTOR")]],
    "ET060": [[("A","ROCK_KIN"),("B","PPP1R12_REG_SITE")]],
    "ET063": [[("A","FILAMIN_ACTIN")]],
    "ET064": [[("A","PLASTIN_ACTIN")]],
    "ET065": [[("A","NEURABIN_ACTIN")]],
    "ET066": [[("A","ACTN_CH1_CH2")]],
    "ET067": [[("A","VASP_EVH2")]],
    "ET068": [[("A","COFILIN_ADFH")]],
    "ET069": [[("A","PROFILIN_ACTIN"),("B","ACTIN_FOLD")]],
    "ET070": [[("A","CORT_F_ACTIN")]],
    "ET071": [[("A","ABI_WRC"),("B","ARP2_ARP3")]],
    "ET072": [[("A","ARP2_ARP3"),("B","ARP2_ARP3")]],
    "ET073": [[("A","ARPC2_INTERFACE"),("B","ARP2_ARP3")]],
    "ET080": [[("A","ECM_LAMININ_ARCH")]],
    "ET081": [[("A","ECM_LAMININ_ARCH")]],
    "ET082": [[("A","ECM_LAMININ_ARCH")]],
    "ET083": [[("A","ECM_COLLAGEN_ARCH")]],
    "ET084": [[("A","ECM_PERLECAN_ARCH")]],
    "ET085": [[("A","ECM_SPONDIN_ARCH")]],
    "ET086": [[("A","ECM_ITGA_LIGAND"),("B","ITGA_FG_GAP")]],
    "ET091": [[("A","PIPK_KIN")]],
    "ET093": [[("B","TLN_PIP2")]],
    "ET094": [[("A","PLC_LIPID_CATALYSIS")]],
    "ET097": [[("B","PKC_C1")]],
    "ET098": [[("A","DGK_LIPID_CATALYSIS")]],
}
PAIR_POSITIVE_STATES = {SUPPORTED, ALTERNATIVE, OBSERVED, PARTIAL, PRESCREEN}


def load_network(root):
    nodes = keyed(read_rows(root / NODE_FILE), "protein_id")
    edges = keyed(read_rows(root / EDGE_FILE), "Edge_ID")
    features = keyed(read_rows(root / FEATURE_FILE), *FEATURE_KEY, allow_empty=("protein_id",))
    for edge in edges.values():
        if any(edge[k] not in nodes for k in ("Source_protein_id", "Target_protein_id")):
            raise ValueError(f"Unknown endpoint on {edge['Edge_ID']}")
    for fid, row in features.items():
        edge = edges[row["Edge_ID"]]
        side = row["Endpoint"]
        if row["Template_ID"] != edge["Template_ID"] or side not in {"A", "B", "PAIR"}:
            raise ValueError(f"Invalid template or endpoint on {fid}")
        if side in {"A", "B"}:
            expected = edge["Source_protein_id" if side == "A" else "Target_protein_id"]
            if row["protein_id"] != expected or nodes[expected]["Node_type"] != "protein":
                raise ValueError(f"Mismatched protein on {fid}")
    return nodes, edges, features


def load_pair_evidence(path, edges, features):
    if not path:
        return {}
    result = {}
    for row in read_rows(path, "\t"):
        eid, rid = row["edge_id"], row["pair_requirement"]
        edge = edges[eid]
        key = eid, rid
        if key in result or not row["source_reference"] or not row["evidence_basis"]:
            raise ValueError(f"Missing or duplicate pair evidence {key}")
        if (row["template_id"] != edge["Template_ID"] or row["source_protein_id"] != edge["Source_protein_id"]
                or row["target_protein_id"] != edge["Target_protein_id"]
                or not any(f["Edge_ID"] == eid and f["Endpoint"] == "PAIR" and f["Requirement"] == rid
                           for f in features.values())):
            raise ValueError(f"Pair evidence is outside the exact Atlas requirement: {key}")
        if row["status"] not in {SUPPORTED, CONFLICT, PARTIAL}:
            raise ValueError(f"Unsupported pair evidence status {row['status']}")
        result[key] = row
    return result


def legacy_feature(row):
    """Translate source states to numeric evidence; pending zeroes remain null."""
    published_status = row.get("feature_state", "").strip().casefold().replace(" ", "_")
    published_aliases = {"recovered_component_support": PARTIAL, "component_support": PARTIAL,
                         "reported_component_support_pending": PENDING,
                         "context_supported": SUPPORTED, "context_supported_site": SUPPORTED,
                         "alternative_supported": ALTERNATIVE, "observed_component": OBSERVED,
                         "assessed_pattern_not_recovered": ABSENT, "context_conflict": CONFLICT,
                         "sequence_prescreen": PRESCREEN, "assessment_pending": PENDING}
    if published_status in published_aliases:
        state = published_aliases[published_status]
        if state == PENDING:
            return PENDING, None
        score = row.get("feature_support_0_1", "")
        defaults = {SUPPORTED:1., OBSERVED:1., ALTERNATIVE:1., ABSENT:0., PARTIAL:.5, PRESCREEN:.5, CONFLICT:0.}
        value = float(score) if score not in (None, "") else defaults[state]
        if not valid_score(value):
            raise ValueError("Published feature score outside [0, 1]")
        return state, value
    status = row.get("Atlas_feature_state", "").strip().casefold().replace(" ", "_")
    if row.get("Evo_status") == "CONTEXT_CONFLICT" or status == "context_conflict":
        return CONFLICT, 0.0
    if row.get("Batch4_motif_requirement_state") == "context_supported_endpoint_feature":
        loci = json.loads(row.get("Batch4_motif_loci") or "[]")
        if loci:
            return SUPPORTED, 1.0
    aliases = {"partial_component": PARTIAL, "context_supported_site": SUPPORTED,
               "observed_component": OBSERVED, "assessed_pattern_not_recovered": ABSENT,
               "context_conflict": CONFLICT}
    upper = aliases.get(status, status.upper())
    assessed = row.get("Atlas_assessed", "").casefold() in {"true", "1"}
    if upper in {SUPPORTED, OBSERVED, ALTERNATIVE, ABSENT, PARTIAL, PRESCREEN, CONFLICT} and assessed:
        score = row.get("Atlas_feature_support_0_1", "")
        defaults = {SUPPORTED: 1., OBSERVED: 1., ALTERNATIVE: 1., ABSENT: 0., PARTIAL: .5,
                    PRESCREEN: .5, CONFLICT: 0.}
        value = float(score) if score else defaults[upper]
        if not valid_score(value):
            raise ValueError("Legacy feature score outside [0, 1]")
        return upper, value
    if status in {"domain_prescreen_support", "domain_prescreen", "region_topology_support",
                  "partial_domain_support", "regional_support", "component_prescreen", "domain_component_support"}:
        return PARTIAL, .5
    if status in {"sequence_prescreen_support", "sequence_prescreen", "prescreen_context_pending"}:
        return PRESCREEN, .5
    if status == "assessed_pattern_not_recovered" and row["Atlas_assessed"].casefold() in {"true", "1"}:
        # Legacy absence is scoped to the legacy assessed pattern.
        return ABSENT, 0.
    if row.get("Batch4_motif_requirement_state") == "mapped_prescreen_context_pending":
        return PRESCREEN, .5
    return PENDING, None


def pair_sequence_assessment(edge_id, template_id, feature_lookup, endpoint_results=None):
    """Score configured complementary sequence signatures, not endpoint averages."""
    alternatives = PAIR_SEQUENCE_RULES.get(template_id, [])
    if not alternatives:
        return PENDING, None, [], "No sequence-pair rule is configured"
    outcomes = []
    for signature in alternatives:
        observed = []
        missing = False
        for side, requirement in signature:
            row = feature_lookup.get((edge_id, template_id, side, requirement))
            if row is None:
                missing = True
                continue
            if endpoint_results is None:
                state, score = legacy_feature(row)
            else:
                state, score = endpoint_results[side][row["protein_id"], requirement]
            observed.append((side, requirement, state, score, row))
        if len(observed) != len(signature) or missing:
            outcomes.append((PENDING, None, observed, signature))
            continue
        if all(state in PAIR_POSITIVE_STATES and score is not None for _, _, state, score, _ in observed):
            score = sum(score for _, _, _, score, _ in observed) / len(observed)
            outcomes.append((SUPPORTED if score >= 1.0 else PARTIAL, score, observed, signature))
        elif any(state in {ABSENT, CONFLICT} for _, _, state, _, _ in observed):
            if any(state == CONFLICT for _, _, state, _, _ in observed):
                outcomes.append((CONFLICT, 0.0, observed, signature))
            else:
                outcomes.append((ABSENT, 0.0, observed, signature))
        else:
            outcomes.append((PENDING, None, observed, signature))
    supported = [x for x in outcomes if x[1] is not None and x[1] > 0]
    def basis(observed):
        return "; ".join(f"{side}:{requirement}={state}; support={score}" for side, requirement, state, score, _ in observed)
    if supported:
        chosen = max(supported, key=lambda x: x[1])
        return chosen[0], chosen[1], chosen[2], "Complementary sequence signature set recovered: " + basis(chosen[2])
    assessed = [x for x in outcomes if x[1] is not None]
    if assessed and len(assessed) == len(outcomes):
        chosen = assessed[0]
        return chosen[0], chosen[1], chosen[2], "Configured sequence-pair signatures assessed without positive recovery: " + basis(chosen[2])
    remaining = [item for x in outcomes for item in x[2]]
    return PENDING, None, remaining, "At least one required sequence signature remains unassessed: " + basis(remaining)


def edges_and_features(edges, features, assessment, crosswalk, tails, pair_evidence):
    by_assessment = {(r["protein_id"], r["requirement_id"]): r for r in assessment}
    mapped = defaultdict(set)
    for row in crosswalk:
        if row["relation"] in {"EQUIVALENT_ENDPOINT_FEATURE", "COMPONENT_OF_SIGNATURE"}:
            mapped[row["previous_rule_id"]].add(row["canonical_requirement_id"])
    extra = {}
    scores = defaultdict(lambda: defaultdict(dict))
    feature_lookup = {(fid[0], fid[1], fid[2], fid[4]): row for fid, row in features.items()}
    # Complete endpoint assessments before any pair consumes them.
    for fid in sorted(features, key=lambda key: key[2] == "PAIR"):
        feature = features[fid]
        eid, template, side, protein, rid = fid
        provenance = []
        links = sorted(req for req in mapped[rid] if (protein, req) in by_assessment)
        sites = tails.get(protein, {}).get(rid, [])
        if side == "PAIR":
            pair = pair_evidence.get((eid, rid))
            if pair:
                state, value = (pair["status"], {SUPPORTED: 1., PARTIAL: .5, CONFLICT: 0.}[pair["status"]])
                provenance.append(dict(source=pair["source_reference"], basis=pair["evidence_basis"]))
                observation = pair["evidence_basis"]
            else:
                state, value, components, observation = pair_sequence_assessment(
                    eid, template, feature_lookup, scores[eid])
                provenance.extend(dict(endpoint=side, requirement=req, state=component_state,
                                       support=component_score, observation=row.get("Observation", ""),
                                       loci=row.get("Evo_loci", ""))
                                  for side, req, component_state, component_score, row in components)
            if observation:
                feature = feature | {"Observation": observation}
        else:
            state, value = legacy_feature(feature)
            if feature.get('Computed_observations'):
                provenance.extend(json.loads(feature['Computed_observations']))
            if feature.get('Superseded_prior_evidence'):
                provenance.append(dict(source='Earlier reviewed evidence; current evidence contract changed',previous=json.loads(feature['Superseded_prior_evidence'])))
            if value is not None and not feature.get('Computed_observations'):
                provenance.append(dict(source=f"{FEATURE_FILE}:{eid}:{side}:{rid}",
                                       legacy_state=feature.get("Atlas_feature_state", feature.get("feature_state", "")), legacy_score=feature.get("Atlas_feature_support_0_1", feature.get("feature_support_0_1", ""))))
            if sites:
                scope = None
                if state == CONFLICT:
                    scope = feature.get("Evo_loci") or "[]"
                if scope:
                    conflicts = {(a, b) for a, b, _, label in json.loads(scope) if label == CONFLICT}
                    sites = sites + [r | dict(state=CONFLICT) for r in sites if (r["start"], r["end"]) in conflicts]
                new_state, new_value = resolve(sites)
                provenance.extend(sites)
                if state == CONFLICT and (new_state not in {CONFLICT, MIXED}):
                    state, value = MIXED, None
                elif new_value is not None or new_state == MIXED:
                    state, value = new_state, new_value
        scores[eid][side][protein, rid] = (state, value)
        detail = dict(FRE_score_version=VERSION, FRE_legacy_eligibility=feature.get("Evo_network_eligible", ""),
                      FRE_assessment_state=state, FRE_observed_support=value,
                      FRE_assessment_enabled=True, FRE_computational_scoring_enabled=True,
                      FRE_requirement_applicability=APPLICABLE, FRE_experimental_scoring_gate="none",
                      FRE_mapped_family_requirements=content(links), FRE_observation_sources=content(provenance),
                      FRE_claim_status=CLAIM)
        if side == "PAIR":
            detail["Observation"] = feature.get("Observation", "")
        extra[fid] = detail
    # Assess mapped templates even when a dedicated PAIR feature row was not configured;
    # the edge summary is the existing field for those cases, so no feature row is added.
    for eid, edge in edges.items():
        if not scores[eid]["PAIR"] and edge["Template_ID"] in PAIR_SEQUENCE_RULES:
            state, value, _, _ = pair_sequence_assessment(eid, edge["Template_ID"], feature_lookup, scores[eid])
            scores[eid]["PAIR"][("", "sequence_pair_feature")] = (state, value)
    extra_edges = {}
    for eid, edge in edges.items():
        groups = scores[eid]
        source, target, pair = (requirement_stats(groups[side]) for side in ("A", "B", "PAIR"))
        combined = requirement_stats({(side, key): value for side in ("A", "B")
                                      for key, value in groups[side].items()})
        extra_edges[eid] = dict(
            FRE_score_version=VERSION, FRE_mechanism=edge["Interaction_type"],
            FRE_source_endpoint_support=source["normalized_support"], FRE_target_endpoint_support=target["normalized_support"],
            FRE_endpoint_normalized_support=combined["normalized_support"], FRE_endpoint_coverage=combined["coverage"],
            FRE_endpoint_observed_support=combined["observed_support"], FRE_source_endpoint_coverage=source["coverage"],
            FRE_target_endpoint_coverage=target["coverage"], FRE_pair_specific_support=pair["normalized_support"],
            FRE_pair_coverage=pair["coverage"], FRE_endpoint_assessed=combined["assessed"],
            FRE_endpoint_requirements=combined["requirements"], FRE_pair_requirements=pair["requirements"],
            FRE_conflicting_requirements=source["conflicts"] + target["conflicts"] + pair["conflicts"],
            FRE_unresolved_requirements=sum(x["requirements"] - x["assessed"] for x in (source, target, pair)),
            FRE_topology_context_supported_requirements=sum(
                bool(value and rid in {ALPHA, "ITGB_TM_TAIL", "ITGA_TM", "ITGB_NPXY_PROX", "ITGB_NXXY_DIST"})
                for side in ("A", "B") for (_, rid), (_, value) in groups[side].items()
            ),
            FRE_pair_resolution="SEQUENCE_PAIR_FEATURES_ASSESSED" if pair["assessed"] else "PAIR_CONTEXT_UNRESOLVED",
            FRE_claim_status=CLAIM, FRE_experimental_scoring_gate="none",
        )
    return extra, extra_edges, scores


def requirement_stats(unique_requirements, partial=None):
    scores = [partial if partial is not None and state in {PARTIAL, PRESCREEN} else score
              for state, score in unique_requirements.values() if score is not None]
    count = len(unique_requirements)
    return dict(requirements=count, assessed=len(scores), coverage=len(scores)/count if count else None,
                normalized_support=sum(scores)/len(scores) if scores else None,
                observed_support=sum(scores)/count if scores else None,
                conflicts=sum(state in {CONFLICT, MIXED} for state, _ in unique_requirements.values()))


def node_metadata(nodes, requirements, candidates, evidence):
    extra = {}
    expected = defaultdict(list)
    for row in requirements:
        expected[row["protein_id"]].append(row)
    prepared = {}
    for protein, node in nodes.items():
        rows = expected[protein]
        metrics = node_score(rows)
        prepared[protein] = rows
        components = metrics["components"]
        observations = evidence.get(protein, [])
        distinct_loci = {(x["start"], x["end"], x.get("peptide", "")) for x in observations
                         if x.get("start") and x.get("peptide") and x["state"] in {SUPPORTED, ALTERNATIVE}}
        extra[protein] = dict(
            FRE_score_version=VERSION, FRE_family_identity=node["putative_audited_family"],
            FRE_family_config_id=candidates.get(protein, {}).get("family_id", ""),
            FRE_expected_modules=candidates.get(protein, {}).get("new_reference_expected_modules", ""),
            FRE_observed_pfam_architecture=node["Pfam_architecture"], FRE_observed_cdd_architecture=node["CDD_architecture"],
            FRE_configured_requirement_count=len(rows),
            FRE_family_specific_normalized_score=metrics["normalized"],
            FRE_family_specific_observed_support=metrics["observed"],
            FRE_family_specific_assessment_coverage=metrics["coverage"],
            FRE_applicable_scoring_capacity=metrics["capacity"] if rows else None,
            FRE_assessed_scoring_capacity=metrics["assessed_capacity"] if rows else None,
            FRE_architecture_points_40=(40 * components["architecture"]["observed_fraction"]
                                       if components["architecture"]["observed_fraction"] is not None else None),
            FRE_functional_domain_points_35=(35 * components["functional_domain"]["observed_fraction"]
                                             if components["functional_domain"]["observed_fraction"] is not None else None),
            FRE_sequence_points_25=(25 * components["sequence"]["observed_fraction"]
                                    if components["sequence"]["observed_fraction"] is not None else None),
            FRE_component_breakdown=content(components) if rows else "",
            FRE_observation_count=len(observations), FRE_context_supported_locus_count=len(distinct_loci),
            FRE_assessed_requirement_count=sum(c["assessed"] for c in components.values()),
            FRE_mixed_evidence_requirement_count=sum(r["assessment_state"] == MIXED for r in rows),
            FRE_unresolved_applicability_count=sum(r["requirement_applicability"] == UNRESOLVED for r in rows),
            FRE_claim_status=CLAIM, FRE_score_provenance=PROVENANCE,
        )
    return extra, prepared


def overlay(out, source, detail, filename, log_name):
    def row_with_overlay(key, row):
        additions = detail[key]
        if additions.keys() & row.keys():
            raise ValueError(f"Overlay attempts to replace source fields in {filename}")
        return row | additions

    first_key, first_row = next(iter(source.items()))
    original_columns = list(row_with_overlay(first_key, first_row))
    columns = published_columns(filename, original_columns)
    omitted = set(original_columns) - set(columns)
    retired = omitted & RETIRED_FIELDS.get(filename, set())
    aliases = {old: kept for old, kept in ALIASES.get(filename, {}).items()
               if old in omitted and kept in columns}
    cleared_warnings = Counter()

    def records():
        for key, row in source.items():
            merged = row_with_overlay(key, row)
            for old, kept in tuple(aliases.items()):
                if str(merged[old]) != str(merged[kept]):
                    del aliases[old]
            yield published_row(filename, merged, columns, cleared_warnings)

    csv_out(out / filename, records(), columns)
    for (key, row), new in zip(source.items(), read_rows(out / filename), strict=True):
        expected = published_row(filename, row_with_overlay(key, row), columns, Counter())
        if new != {col: "" if value is None else str(value) for col, value in expected.items()}:
            raise ValueError(f"Published field changed during round trip in {filename} for {key}")

    def audit():
        for key, source_row in source.items():
            for field, value in detail[key].items():
                if value is None or value == "":
                    continue
                identity = {"protein_id": source_row.get("protein_id", ""),
                            "edge_id": source_row.get("Edge_ID", ""), "requirement_id": source_row.get("Requirement", ""),
                            "endpoint": source_row.get("Endpoint", "")}
                yield identity | dict(field=field, previous_value="", updated_value=value, source=filename,
                    source_evidence_field="FRE_observation_sources" if "FRE_observation_sources" in detail[key] else "scoped assessment ledger",
                    method="versioned evidence overlay", policy_version=VERSION, reason=PROVENANCE)
    csv_out(out / log_name, audit(), ["protein_id", "edge_id", "requirement_id", "endpoint", "field",
        "previous_value", "updated_value", "source", "source_evidence_field", "method", "policy_version", "reason"])
    archived = omitted - aliases.keys() - retired
    return dict(rows=len(source), original_columns=len(original_columns), retained_columns=len(columns),
                removed_exact_aliases=aliases, removed_obsolete_eligibility_fields=sorted(retired),
                omitted_prior_fields_available_from_source=sorted(archived & first_row.keys()),
                omitted_fields_available_from_change_log=sorted(archived - first_row.keys()),
                cleared_resolved_warning_tags=dict(cleared_warnings))


def ranked(values):
    indexes = {}
    offset = 0
    for _, cohort in groupby(sorted(values.items(), key=lambda item: item[1], reverse=True), key=lambda pair: pair[1]):
        group = list(cohort)
        rank = offset + (len(group) + 1) / 2
        indexes.update({key: rank for key, _ in group})
        offset += len(group)
    return indexes


def compare(primary, candidate):
    ids = primary.keys() & candidate.keys()
    aa = {k: primary[k] for k in sorted(ids) if primary[k] is not None and candidate[k] is not None}
    bb = {k: candidate[k] for k in aa}
    if not aa:
        return dict(comparable=0, rank_correlation=None, top_decile_overlap=None, mean_score_change=None)
    ra, rb = ranked(aa), ranked(bb)
    mean = (len(aa) + 1) / 2
    da = [ra[k] - mean for k in aa]
    db = [rb[k] - mean for k in aa]
    den = math.sqrt(sum(v*v for v in da) * sum(v*v for v in db))
    k = max(1, math.ceil(len(aa)/10))
    # Include tied score at the decile boundary.
    cutoff_a, cutoff_b = sorted(aa.values(), reverse=True)[k-1], sorted(bb.values(), reverse=True)[k-1]
    top_a = {key for key, v in aa.items() if v >= cutoff_a}
    top_b = {key for key, v in bb.items() if v >= cutoff_b}
    return dict(comparable=len(aa), rank_correlation=sum(a*b for a,b in zip(da,db))/den if den else None,
                top_decile_overlap=len(top_a & top_b)/len(top_a | top_b),
                mean_score_change=sum(bb[key]-aa[key] for key in aa)/len(aa))


def sensitivity(nodes, edges):
    primary = {key: node_score(rows)["normalized"] for key, rows in nodes.items()}
    primary_edges = {key: requirement_stats(counts["A"] | counts["B"])["normalized_support"]
                     for key, counts in edges.items()}
    node_variants = {}
    for name, weights, partial in (("equal_components", dict(architecture=100/3, functional_domain=100/3, sequence=100/3), .5),
                                  ("domain_emphasis", dict(architecture=30, functional_domain=45, sequence=25), .5),
                                  ("partial_low", BASE_WEIGHTS, .25), ("partial_high", BASE_WEIGHTS, .75)):
        values = {key: node_score(rows, weights, partial)["normalized"] for key, rows in nodes.items()}
        node_variants[name] = compare(primary, values) | {"weights": weights, "partial_support": partial}
    edge_variants = {
        f"partial_{p}": compare(primary_edges, {key: requirement_stats(s["A"] | s["B"], p)["normalized_support"]
                                               for key, s in edges.items()}) for p in (.25, .75)
    }
    edge_variants["observed_endpoint_support"] = compare(primary_edges, {
        key: requirement_stats(s["A"] | s["B"])["observed_support"] for key, s in edges.items()
    })
    return dict(node=node_variants, edge=edge_variants,
                rationale="Primary 40/35/25 weights retained. All sensitivity variants use the same observations; tied ranks use midranks.")



