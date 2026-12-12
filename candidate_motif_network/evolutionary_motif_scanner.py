#!/usr/bin/env python3
"""Score evolutionary motif evidence for the candidate motif workflow."""
from collections import Counter, defaultdict
import csv
import math
from pathlib import Path
import re


COMPONENTS = (
    "regex_match", "atlas_role_match", "expected_region", "family_architecture",
    "topology", "orthogroup_site_conservation",
)
REGIONS = {
    "ITGA_FG_GAP": {"extracellular", "ectodomain", "propeller", "alpha_propeller", "fg_gap", "ca_loop"},
    "ITGA_GFFKR": {"cytoplasmic_tail"},
    "ITGB_MIDAS": {"beta_i", "midas"},
    "ITGB_NPXY_PROX": {"cytoplasmic_tail"},
    "ITGB_NXXY_DIST": {"cytoplasmic_tail"},
    "ITGB_TM_TAIL": {"tm_tail_junction", "cytoplasmic_tail"},
    "ITGB_BETA_I": {"egf", "beta_egf"},
    "ECM_RGD": {"extracellular", "ectodomain", "ligand_loop"},
    "ECM_PHSRN": {"extracellular", "ectodomain", "ligand_loop", "fn3_synergy_loop"},
}
CRITICAL_TYPES = {
    "STRUCTURAL_CYSTEINE_PRESCREEN", "CALCIUM_LOOP_REGION_SIGNATURE",
    "TOPOLOGY_JUNCTION_PRESCREEN", "ACTIVE_SITE", "COMPOSITE_ACTIVE_SITE", "PTM_SITE",
}
MEMBRANE_RULES = frozenset(REGIONS) | {"ECM_PHSRN"}
V2_MATCH_CLASSES = {
    "canonical_reference_screen": "CANONICAL_OR_DEGENERATE", "degenerate": "CANONICAL_OR_DEGENERATE",
    "physicochemical": "PHYSICOCHEMICAL_ALTERNATIVE", "exploratory": "EXPLORATORY",
}
REGION_FIELDS = {
    "architecture_supported": "family_architecture",
    "topology_supported": "topology",
    "functional_site_supported": "functional_site",
    "accessibility_supported": "accessibility",
}
HIT_FIELDS = [
    "protein_id", "species", "family", "orthogroup", "parent_rule_id", "variant_id",
    "locus_id", "feature_type", "scoring_mode", "start_aa", "end_aa", "matched_sequence",
    "component_values", "checks", "orthogroup_conservation_fraction", "alignment_status",
    "deterministic_variant_score", "network_eligible", "network_score", "decision",
    "missing_gates", "evidence_unit", "provenance", "match_class", "regex_observed",
    "sequence_evidence_component", "assessed_component_weight", "observed_support_lower_bound",
    "assessed_normalized_support",
]
FEATURE_FIELDS = [
    "protein_id", "species", "family", "orthogroup", "parent_rule_id", "match_count",
    "locus_count", "variant_ids", "best_variant_id", "best_match_start", "feature_score",
    "best_network_variant_id", "network_score", "network_eligible", "status", "evidence_unit",
    "assessed_component_weight", "assessed_normalized_support", "external_rule_status",
]
EDGE_FIELDS = [
    "edge_id", "template_id", "species", "source", "target", "required_interfaces",
    "supported_interfaces", "unresolved_rules", "conflicting_rules", "variant_evidence_units",
    "evidence_readiness", "deterministic_interface_score", "Claim_status", "Source_url",
    "Rule_source_url", "evidence_origin", "interface_evidence", "pair_context_status",
    "pair_context_evidence", "pair_requirement", "prior_edge_confidence", "prior_edge_floor_0_100",
    "source_node_type", "target_node_type", "hypothesis_retained",
]


def blueprint_scoring(policy):
    return policy.get("deterministic_evolutionary_scoring", {}).get("version") == "motif-evo-2.0"


def scoring_settings(policy):
    settings = policy.get("deterministic_evolutionary_scoring")
    if settings is None:
        return None
    weights = settings["weights"]
    if (set(weights) != set(COMPONENTS) or
        any(type(v) not in (int, float) or not math.isfinite(v) or v < 0 for v in weights.values()) or
        not math.isclose(sum(weights.values()), 1, rel_tol=0, abs_tol=1e-9)):
        raise ValueError("Evolutionary scoring requires six nonnegative finite weights summing to one")
    if settings.get("override_base_weights") is not False:
        raise ValueError("Evolutionary scoring must leave canonical weights separate")
    digits = settings["round_digits"]
    if type(digits) is not int or not 0 <= digits <= 12:
        raise ValueError("Invalid evolutionary score rounding precision")
    for key in ("alpha_juxtamembrane_max_offset", "distal_st_max_spacing"):
        if key in settings and (type(settings[key]) is not int or settings[key] < 1):
            raise ValueError(f"{key} must be a positive integer")
    return settings


def claim_metadata(pair, policy):
    config = policy.get("atlas_claim_policy", {})
    default = config.get("default_claim_status", "EVIDENCE_BASED_HYPOTHESIS")
    pair_status = pair.get("Claim_status", "")
    # An exception must come from this pair's own cited source metadata.
    if (pair_status == "SOURCE_SUPPORTED_SCHISTOSOMA_INTERACTION" and
        pair.get("Source_url", "").strip() and "schistosoma" in pair.get("Evidence_origin", "").lower()):
        status = pair_status
    else:
        status = default
    return {
        "Claim_status": status,
        "atlas_claim_declaration": config.get("declaration", ""),
        "source_claim_status": pair_status,
        "biological_scope": pair.get("Biological_scope", ""),
        "Source_url": pair.get("Source_url", ""),
        "Rule_source_url": pair.get("Rule_source_url", ""),
        "evidence_origin": pair.get("Evidence_origin", ""),
    }


def read_tsv(path, fields):
    if path is None:
        return []
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(fields) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} missing TSV columns: {', '.join(sorted(missing))}")
        return list(reader)


def evidence_flag(value):
    value = (value or "").strip().lower()
    if value in ("", "unknown", "not_evaluated", "not_assessed", "na"):
        return "unknown"
    if value in ("true", "yes", "1", "pass", "supported", "verified"):
        return "pass"
    if value in ("false", "no", "0", "fail", "conflict", "rejected"):
        return "fail"
    raise ValueError(f"Unrecognized evidence value: {value!r}")


def load_regions(path, sequences):
    by_protein = defaultdict(list)
    for line, row in enumerate(read_tsv(path, ["protein_id", "region_type", "start_aa", "end_aa", *REGION_FIELDS]), 2):
        protein = row["protein_id"]
        if protein not in sequences:
            raise ValueError(f"{path}:{line}: interval requires a resolved candidate sequence: {protein}")
        start, end = int(row["start_aa"]), int(row["end_aa"])
        if not 1 <= start <= end <= len(sequences[protein]):
            raise ValueError(f"{path}:{line}: interval outside candidate sequence")
        by_protein[protein].append({
            "start": start, "end": end, "type": row["region_type"].strip().lower().replace("-", "_"),
            "checks": {target: evidence_flag(row[key]) for key, target in REGION_FIELDS.items()},
            "source": row.get("source") or f"{path}:{line}",
        })
    return by_protein


def load_rule_support(path, sequences, rule_ids, expectations=None):
    support = defaultdict(list)
    for line, row in enumerate(read_tsv(path, ["protein_id", "rule_id", "status"]), 2):
        key = (row["protein_id"], row["rule_id"])
        if key[0] not in sequences or key[1] not in rule_ids:
            raise ValueError(f"{path}:{line}: rule support requires a resolved candidate and atlas rule")
        if expectations is not None and key not in expectations:
            raise ValueError(f"{path}:{line}: rule support is outside the curated candidate scope")
        support[key].append({"status": evidence_flag(row["status"]), "source": row.get("source") or f"{path}:{line}"})
    return support


def load_pair_support(path, pairs):
    support = {}
    edge_ids = {edge["Edge_ID"] for edge in pairs}
    for line, row in enumerate(read_tsv(path, ["Edge_ID", "status", "evidence_reference"]), 2):
        edge, reference = row["Edge_ID"], row["evidence_reference"].strip()
        if edge not in edge_ids or not reference:
            raise ValueError(f"{path}:{line}: supply a known Edge_ID and review citation")
        status = evidence_flag(row["status"])
        record = {"status": status, "evidence_reference": reference, "source": f"{path}:{line}"}
        if edge in support:
            raise ValueError(f"{path}:{line}: duplicate pair review for {edge}")
        support[edge] = record
    return support


def apply_checks(target, updates):
    for key, value in updates.items():
        if value == "fail" or (value == "pass" and target.get(key) != "fail"):
            target[key] = value


def interval_checks(parent, hit, intervals, sequence, settings):
    start, end = hit["start"], hit["end"]
    if parent == "ITGA_GFFKR":
        tail = re.search(r"G[FY][FY][ACDEFGHIKLMNPQRSTVWY][RK]" if settings.get("version") == "motif-evo-2.0"
                         else r"GFF.R", hit["residues"])
        if tail:
            start, end = start + tail.start(), start + tail.end() - 1
    candidates = set(hit.get("region_types") or REGIONS.get(parent, ()))
    if hit["feature_group"] == "propeller_blade":
        candidates = {"propeller", "alpha_propeller", "fg_gap"}
    elif hit["feature_group"] == "propeller_ca_block":
        candidates = {"propeller", "alpha_propeller", "ca_loop"}
    located = [v for v in intervals if v["start"] <= start <= end <= v["end"]]
    expected = [v for v in located if v["type"] in candidates]
    checks = {}
    if expected:
        checks["region"] = "pass"
    incompatible = {"extracellular", "ectodomain", "beta_i", "egf", "beta_egf"} if parent in {
        "ITGA_GFFKR", "ITGB_NPXY_PROX", "ITGB_NXXY_DIST", "ITGB_TM_TAIL"
    } else {"cytoplasmic_tail", "transmembrane"} if parent in MEMBRANE_RULES else {"extracellular", "ectodomain", "transmembrane"}
    if any(v["type"] in incompatible for v in located):
        checks["region"] = "fail"
    for record in located:
        # A positive site or topology review belongs to the expected region.
        flags = {k: v for k, v in record["checks"].items() if record in expected or v == "fail"}
        apply_checks(checks, flags)
    if expected and parent in {"ITGA_GFFKR", "ITGB_TM_TAIL"}:
        membranes = [v for v in intervals if v["type"] == "transmembrane"]
        if parent == "ITGA_GFFKR":
            crosses = len(membranes) == 1 and 0 < start - membranes[0]["end"] <= settings.get("alpha_juxtamembrane_max_offset", 40)
        else:
            crosses = len(membranes) == 1 and start <= membranes[0]["end"] < end
        if not crosses:
            if membranes:
                checks["region"] = "fail"
            elif checks.get("region") == "pass":
                checks.pop("region")
    if expected and parent in {"ITGB_NPXY_PROX", "ITGB_NXXY_DIST"}:
        tail_start = min(v["start"] for v in expected)
        tail_end = max(v["end"] for v in expected)
        proximal = list(re.finditer(r"NP.[YF]", sequence[tail_start-1:tail_end]))
        if parent == "ITGB_NPXY_PROX":
            first = tail_start + proximal[0].start() if proximal else None
            is_alternative = bool(hit.get("alternative_site"))
            if (first is not None and (start > first if is_alternative else start != first)) or (first is None and not is_alternative):
                checks["region"] = "fail"
        if parent == "ITGB_NXXY_DIST":
            earlier = [m for m in proximal if tail_start + m.end() - 1 < start]
            spacer = sequence[tail_start + earlier[-1].end() - 1:start-1] if earlier else ""
            if not earlier and settings.get("version") != "motif-evo-2.0":
                checks["region"] = "fail"
            checks["distal_spacing"] = ("pass" if earlier and len(spacer) <= settings.get("distal_st_max_spacing", 70)
                                        and any(residue in "ST" for residue in spacer) else
                                        "unknown" if settings.get("version") == "motif-evo-2.0" else "fail")
    if checks.get("region") == "pass" and parent in {"ITGA_FG_GAP", "ITGB_BETA_I", "ITGB_MIDAS"}:
        domain_types = candidates - {"ectodomain", "extracellular"}
        if any(v["type"] in domain_types for v in expected):
            checks["domain_region"] = "pass"
    return checks, sorted({v["source"] for v in located})


def conservation_for_hit(locus, hit):
    supports = [s for s in locus["alignment_support"] if
                (s.get("start_aa"), s.get("end_aa")) == (hit["start"], hit["end"])]
    fractions = []
    for item in supports:
        if not item["anchors"]:
            continue
        species = item.get("assessable_species_by_protein", {})
        peers = {p for p in item["assessable_proteins"] if species.get(p) not in (None, locus["species"])}
        if peers and locus["protein_id"] in item["matched_proteins"]:
            fractions.append(len(peers.intersection(item["matched_proteins"])) / len(peers))
    if fractions:
        return max(fractions), "EVALUATED"
    if supports:
        return None, "INSUFFICIENT_SPECIES_SUPPORT" if any(s["anchors"] for s in supports) else "UNANCHORED_ALIGNMENT"
    return None, "NOT_EVALUATED"


def score_hits(loci, variants, policy):
    """Attach per-alias scores and preserve traceable locus and alignment metadata."""
    settings = scoring_settings(policy)
    if not settings:
        return []
    library = {v["variant_id"]: v for v in variants}
    blueprint = blueprint_scoring(policy)
    hits = []
    for locus in loci:
        locus_hits = []
        for hit in [*locus["regex_hits"], *locus.get("alternative_hits", [])]:
            variant = library.get(hit["variant_id"], hit)
            checks = dict(hit["context_checks"])
            parent, protein = locus["parent_rule_id"], locus["protein_id"]
            regex_observed = "regex" in hit
            fraction, alignment_status = (conservation_for_hit(locus, hit) if regex_observed else
                                          (None, "ALTERNATIVE_SITE_CONSERVATION_NOT_ASSESSED"))
            sequence_support = hit.get("sequence_evidence_component", 1.0)
            topology_required = not blueprint or parent in MEMBRANE_RULES or checks.get("topology") in ("pass", "fail")
            components = {
                "regex_match": sequence_support,
                "atlas_role_match": 1.0,
                "expected_region": {"pass": 1.0, "fail": 0.0}.get(checks.get("region")),
                "family_architecture": {"pass": 1.0, "fail": 0.0}.get(checks.get("family_architecture")),
                "topology": {"pass": 1.0, "fail": 0.0}.get(checks.get("topology")) if topology_required else None,
                "orthogroup_site_conservation": fraction,
            }
            assessed = sum(settings["weights"][k] for k, v in components.items() if v is not None)
            observed = sum(settings["weights"][k] * v for k, v in components.items() if v is not None)
            raw = round(observed, settings["round_digits"])
            required = ["region", "family_architecture"]
            if topology_required:
                required.append("topology")
            if parent in {"ITGA_FG_GAP", "ITGB_BETA_I", "ITGB_MIDAS"}:
                required.append("domain_region")
            if parent == "ITGB_NXXY_DIST":
                required.append("distal_spacing")
            if parent == "ITGB_MIDAS" or hit["feature_type"] in CRITICAL_TYPES:
                required.append("functional_site")
            if parent in {"FAK_GRB2_PY", "PAX_Y_SUB", "SHC_PY"} and "Y" not in hit["residues"]:
                checks["functional_site"] = "fail"
            if parent in {"ECM_RGD", "ECM_PHSRN"}:
                required.append("accessibility")
            if variant.get("scoring_mode") == "exploratory":
                if blueprint:
                    checks["exploratory_equivalence"] = ("pass" if checks.get("functional_site") == "pass" or
                                                         (fraction is not None and fraction > 0) else "unknown")
                    required.append("exploratory_equivalence")
                if parent == "ITGB_MIDAS":
                    checks["metal_site_alignment"] = "pass" if fraction is not None and fraction > 0 else "unknown"
                    required.append("metal_site_alignment")
            relevant = set(required) | {"domain_region", "after_signal_peptide", "secretory_signal",
                                        "structural_context", "partner_interface"}
            conflict = any(checks.get(k) == "fail" for k in relevant)
            missing = [f"{k}:{'CONTEXT_CONFLICT' if checks.get(k) == 'fail' else 'NOT_EVALUATED'}"
                       for k in required if checks.get(k) != "pass"]
            kind = hit.get("match_class", V2_MATCH_CLASSES.get(variant.get("evidence_class"), variant.get("evidence_class", "")))
            if kind == "ALIGNMENT_SIMILARITY_CANDIDATE":
                missing.append("functional_equivalence:NOT_EVALUATED")
            eligible = not conflict and not missing
            pending = "PRESCREEN_CONTEXT_PENDING" if blueprint else "PRESCREEN_ONLY"
            decision = "CONTEXT_CONFLICT" if conflict else "CONTEXT_SUPPORTED" if eligible else pending
            record = {
                **{k: locus[k] for k in ("protein_id", "species", "family", "orthogroup", "parent_rule_id", "locus_id")},
                "variant_id": hit["variant_id"], "feature_type": hit["feature_type"],
                "scoring_mode": variant.get("scoring_mode", ""),
                "start_aa": hit["start"], "end_aa": hit["end"], "matched_sequence": hit["residues"],
                "component_values": components, "checks": checks,
                "orthogroup_conservation_fraction": fraction, "alignment_status": alignment_status,
                "deterministic_variant_score": raw, "network_eligible": eligible,
                "network_score": raw if eligible else None if blueprint else 0.0,
                "decision": decision, "missing_gates": missing,
                "match_class": kind, "regex_observed": regex_observed,
                "sequence_evidence_component": sequence_support,
                "assessed_component_weight": round(assessed, settings["round_digits"]),
                "observed_support_lower_bound": raw,
                "assessed_normalized_support": round(observed/assessed, settings["round_digits"]) if assessed else None,
                "evidence_unit": f"{protein}|{parent}",
                "provenance": {**locus["provenance"], "variant_source": hit["provenance"],
                               "interval_sources": hit["interval_sources"], "reviewed_evidence": hit["reviewed_evidence"],
                               "alternative_site": hit.get("alternative_site"),
                               "alignments": [s for s in locus["alignment_support"] if
                                              (s.get("start_aa"), s.get("end_aa")) == (hit["start"], hit["end"])]},
            }
            hits.append(record)
            locus_hits.append(record)
            hit.update({k: record[k] for k in ("deterministic_variant_score", "network_eligible", "network_score", "decision")})
        if locus_hits:
            best = min(locus_hits, key=lambda h: (not h["network_eligible"], -(h["network_score"] or 0),
                                                 -h["deterministic_variant_score"], h["start_aa"], h["variant_id"]))
            locus["deterministic_variant_score"] = max(h["deterministic_variant_score"] for h in locus_hits)
            for field in ("network_score", "network_eligible", "missing_gates"):
                locus[field] = best[field]
        locus["evidence_unit"] = f"{locus['protein_id']}|{locus['parent_rule_id']}"
    return hits


def aggregate_features(loci, hits, sequences, policy=None, support=None):
    blueprint = blueprint_scoring(policy or {})
    by_feature = defaultdict(list)
    for hit in hits:
        by_feature[hit["evidence_unit"]].append(hit)
    representatives = {f"{row['protein_id']}|{row['parent_rule_id']}": row for row in loci}
    features = []
    for key, locus in sorted(representatives.items()):
        records = by_feature[key]
        best = min(records, key=lambda h: (-h["deterministic_variant_score"], h["start_aa"], h["variant_id"]), default=None)
        eligible = [h for h in records if h["network_eligible"]]
        best_network = min(eligible, key=lambda h: (-h["network_score"], h["start_aa"], h["variant_id"]), default=None)
        if eligible:
            status = "CONTEXT_SUPPORTED"
        elif records:
            status = ("CONTEXT_CONFLICT" if all(h["decision"] == "CONTEXT_CONFLICT" for h in records) else
                      "PRESCREEN_CONTEXT_PENDING" if blueprint else "PRESCREEN_ONLY")
        elif locus["protein_id"] not in sequences:
            status = "NOT_SCANNED"
        else:
            status = (("NO_MATCH_UNDER_ASSESSED_PATTERNS" if blueprint else "NO_MATCH")
                      if locus["context_checks"].get("family_role") == "pass" else
                      "NOT_ASSESSED_NON_REGEX_RULE" if blueprint else "NOT_EVALUATED")
        review = (support or {}).get((locus["protein_id"], locus["parent_rule_id"]), [])
        flags = {row["status"] for row in review}
        external_status = "CONFLICT" if "fail" in flags else "SUPPORTED" if "pass" in flags else ""
        if blueprint:
            if external_status == "CONFLICT":
                status = "CONTEXT_CONFLICT"
                best_network = None
            elif external_status == "SUPPORTED" and status not in ("CONTEXT_CONFLICT", "CONTEXT_SUPPORTED"):
                status = "EXTERNAL_FEATURE_SUPPORT"
        features.append({
            **{k: locus[k] for k in ("protein_id", "species", "family", "orthogroup", "parent_rule_id")},
            "match_count": len(records), "locus_count": len({h["locus_id"] for h in records}),
            "variant_ids": sorted({h["variant_id"] for h in records}),
            "best_variant_id": best["variant_id"] if best else "",
            "best_match_start": best["start_aa"] if best else "",
            "feature_score": best["deterministic_variant_score"] if best else None,
            "assessed_component_weight": best["assessed_component_weight"] if best else None,
            "assessed_normalized_support": best["assessed_normalized_support"] if best else None,
            "best_network_variant_id": best_network["variant_id"] if best_network else "",
            "network_score": best_network["network_score"] if best_network else 0.0 if records and not blueprint else None,
            "network_eligible": bool(best_network) or status=="EXTERNAL_FEATURE_SUPPORT",
            "status": status, "evidence_unit": key, "external_rule_status": external_status,
        })
    return features


def score_edges(spec, observations, hits, sequences, support, policy, pair_support=None, features=()):
    blueprint = blueprint_scoring(policy)
    pair_support = pair_support or {}
    requirements = {r["Edge_ID"]: r for r in spec.get("pair_context_requirements", [])}
    feature_status = {(r["protein_id"], r["parent_rule_id"]): r["status"] for r in features}
    canonical = defaultdict(list)
    for row in observations:
        canonical[row["protein_id"], row["rule_id"]].append(row)
    compatible = defaultdict(list)
    for hit in hits:
        # Structural-region screens remain architecture evidence.
        if hit["network_eligible"] and (blueprint or hit["scoring_mode"] != "structural"):
            compatible[hit["protein_id"], hit["parent_rule_id"]].append(hit)
    result = []
    for edge in spec["pair_expectations"]:
        endpoint_rules = [(side, edge[field], rid.strip())
                          for side, field in (("A", "Source_protein_id"), ("B", "Target_protein_id"))
                          for rid in edge[f"Expected_{side}_rules"].split(";") if rid.strip()]
        evidence = []
        for side, protein, rule_id in dict.fromkeys(endpoint_rules):
            key = protein, rule_id
            observations_for_rule = canonical[key]
            review = support.get(key, [])
            variants = compatible[key]
            best = max(variants, key=lambda hit: hit["network_score"], default=None)
            canonical_pass = any(row["evaluation_status"] == "supported" and row.get("evidence_scope") != "scaffold_context"
                                 for row in observations_for_rule)
            record = {"side": side, "rule_id": rule_id, "protein_id": protein, "review": review}
            if any(row["status"] == "fail" for row in review) or (
                observations_for_rule and all(row["evaluation_status"] == "contradicted" for row in observations_for_rule)
            ) or (blueprint and feature_status.get(key) == "CONTEXT_CONFLICT" and not canonical_pass):
                record.update(status="CONTEXT_CONFLICT", score=None)
            elif protein in sequences and any(row["status"] == "pass" for row in review):
                record.update(status="SUPPORTED", score=1.0, source="supplied_rule_support")
            elif best:
                record.update(status="SUPPORTED", score=best["network_score"], source="variant",
                              evidence_unit=best["evidence_unit"])
            elif canonical_pass:
                record.update(status="SUPPORTED", score=1.0, source="canonical_rule")
            else:
                record.update(status="NOT_EVALUATED", score=None)
            evidence.append(record)
        conflicts = [f"{x['side']}:{x['rule_id']}" for x in evidence if x["status"] == "CONTEXT_CONFLICT"]
        unresolved = [f"{x['side']}:{x['rule_id']}" for x in evidence if x["status"] == "NOT_EVALUATED"]
        units = sorted({x["evidence_unit"] for x in evidence if x.get("source") == "variant"})
        both_sides = {x["side"] for x in evidence if x["status"] == "SUPPORTED"} == {"A", "B"}
        ready = not conflicts and not unresolved and both_sides
        result.append({
            "edge_id": edge["Edge_ID"], "template_id": edge["Template_ID"], "species": edge["Species"],
            "source": edge["Source_protein_id"], "target": edge["Target_protein_id"],
            "required_interfaces": len(evidence), "supported_interfaces": sum(x["status"] == "SUPPORTED" for x in evidence),
            "unresolved_rules": unresolved, "conflicting_rules": conflicts,
            "variant_evidence_units": units if ready else [],
            "evidence_readiness": ("CONTEXT_CONFLICT" if conflicts else "PENDING_INTERFACE" if not ready
                                   else "COMPLETE_CONTEXT_SUPPORT" if units else "NO_ELIGIBLE_VARIANT"),
            "deterministic_interface_score": min(x["score"] for x in evidence) if ready and units else None,
            "interface_evidence": evidence, **claim_metadata(edge, policy),
        })
        if blueprint:
            review = pair_support.get(edge["Edge_ID"], {})
            prior = requirements.get(edge["Edge_ID"], {})
            types = (edge.get("Source_node_type", "protein"), edge.get("Target_node_type", "protein"))
            pair_status = review.get("status", "unknown")
            # A pathway edge can have a nonprotein endpoint with no protein rules.
            covered = {x["side"] for x in evidence}
            required_sides = {side for side, kind in zip(("A", "B"), types) if kind == "protein"}
            endpoints_supported = not conflicts and not unresolved and required_sides <= covered
            state = ("PAIR_CONTEXT_CONFLICT" if conflicts or pair_status == "fail" else
                     "PAIR_CONTEXT_SUPPORTED" if pair_status == "pass" and endpoints_supported else
                     "PENDING_PAIR_CONTEXT_OR_ENDPOINTS")
            result[-1].update(evidence_readiness=state, deterministic_interface_score=None,
                              pair_context_status={"pass": "SUPPORTED", "fail": "CONFLICT", "unknown": "NOT_ASSESSED"}[pair_status],
                              pair_context_evidence=review, pair_requirement=prior.get("Requirement", ""),
                              prior_edge_confidence=edge.get("Edge_confidence", ""),
                              prior_edge_floor_0_100=edge.get("Edge_floor_estimate_0_100", ""),
                              source_node_type=types[0], target_node_type=types[1], hypothesis_retained=True,
                              variant_evidence_units=units)
    return result


def qc(settings, features, hits, edges):
    return {
        "scoring_version": settings["version"], "component_weights": settings["weights"],
        "feature_evidence_units": len(features), "total_regex_matches": sum(h.get("regex_observed", True) for h in hits),
        "alternative_site_matches": sum(not h.get("regex_observed", True) for h in hits),
        "eligible_feature_units": sum(f["network_eligible"] for f in features),
        "feature_status_counts": dict(Counter(f["status"] for f in features)),
        "edge_rows": len(edges),
        "edge_complete_context_support": sum(e["evidence_readiness"] == "COMPLETE_CONTEXT_SUPPORT" for e in edges),
        "edge_pair_context_supported": sum(e["evidence_readiness"] == "PAIR_CONTEXT_SUPPORTED" for e in edges),
        "claim_status_counts": dict(Counter(e["Claim_status"] for e in edges)),
        "base_network_scores_modified": False,
    }


def main(argv=None):
    """Use the same evaluator and output contract as the full motif runner."""
    import argparse
    import sys

    from run import main as run_workflow

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, help="Candidate FASTA file or directory of family FASTAs")
    parser.add_argument("--spec", "--atlas")
    parser.add_argument("--policy")
    parser.add_argument("--context-dir")
    parser.add_argument("--regions")
    parser.add_argument("--rule-support")
    parser.add_argument("--pair-support")
    parser.add_argument("--anchored-rescue")
    parser.add_argument("--discover-aligned-alternatives", action="store_true")
    parser.add_argument("--evolutionary-alignments", help="Verified orthogroup/subgroup alignment manifest")
    parser.add_argument("--alignments-dir", help="Orthogroup FASTAs for unanchored comparisons")
    parser.add_argument("--subgroups", help="Optional protein_id/subgroup TSV for --alignments-dir")
    parser.add_argument("--evidence")
    parser.add_argument("--output", "--out", required=True)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    command = ["--fasta-dir", args.fasta, "--out", args.output]
    for name, value in vars(args).items():
        if name in {"fasta", "output"} or not value:
            continue
        option = "--atlas" if name == "spec" else "--" + name.replace("_", "-")
        command.extend([option] if value is True else [option, value])
    try:
        return run_workflow(command)
    except (ValueError, KeyError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
