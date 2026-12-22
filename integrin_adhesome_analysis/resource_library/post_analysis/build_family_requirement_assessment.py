"""Build v1.1 configuration from the shipped v1 library and optional reviewed overrides."""

import argparse
import csv
import json
from pathlib import Path
import re

from family_requirement_policy import (ALPHA, BETA_DISTAL, BETA_PROXIMAL, BASE_WEIGHTS, CLAIM_TEXT,
    ELIGIBILITY, PENDING, TAGS, UNRESOLVED, VERSION, architecture_metadata, compile_rule, model, tag)
from family_requirement_sources import keyed, read_rows


INPUTS = {
    "families": "family_configurations.csv",
    "requirements": "functional_requirement_library.csv",
    "candidates": "candidate_family_configuration_map.csv",
    "targets": "candidate_requirement_targets.csv",
    "signatures": "signature_library.csv",
    "literature": "literature_reference_register.csv",
}
OPERATORS = {"ALL_OF", "ANY_OF", "AT_LEAST_N", "OPTIONAL", "ORDERED", "SAME_DOMAIN", "SAME_REGION",
             "TOPOLOGY_COMPATIBLE", "CONDITIONAL_ON_ARCHITECTURE", "CONDITIONAL_ON_ROLE"}


def content(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def json_out(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2) + "\n", encoding="utf-8")


def csv_out(path, rows, fields=None):
    rows = iter(rows)
    first = next(rows, None)
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(first or {}))
        writer.writeheader()
        if first is not None:
            writer.writerow(first)
            writer.writerows(rows)


def validate_expression(expr):
    if not isinstance(expr, dict) or expr.get("operator") not in OPERATORS:
        raise ValueError(f"Unsupported requirement expression: {expr}")
    if expr["operator"].startswith("CONDITIONAL_ON_"):
        key = "role" if expr["operator"].endswith("_ROLE") else "architecture"
        if not expr.get(key) or "then" not in expr:
            raise ValueError(f"Missing {key} or then for {expr}")
    if "then" in expr:
        validate_expression(expr["then"])
    if not isinstance(expr.get("selectors", []), list):
        raise ValueError("selectors must be a list")
    for term in expr.get("selectors", []):
        if isinstance(term, dict):
            validate_expression(term)
        elif not isinstance(term, str) or not term:
            raise ValueError(f"Invalid requirement selector {term}")
    if expr["operator"] == "AT_LEAST_N" and int(expr["minimum_loci"]) < 1:
        raise ValueError("minimum_loci must be positive")


def load(root, override_file):
    data = {key: list(read_rows(root / name)) for key, name in INPUTS.items()}
    source = json.loads((root / "family_expected_module_library.json").read_text(encoding="utf-8-sig"))
    data["old_library"] = source
    return compile_library(data, override_file)


def compile_library(data, override_file=None):
    """Compile the current cohort against the shared reference definitions."""
    families = keyed(data["families"], "family_id")
    candidates = keyed(data["candidates"], "protein_id")
    signatures = keyed(data["signatures"], "signature_id")
    definitions = keyed(data["requirements"], "requirement_id")
    targets = keyed(data["targets"], "protein_id", "requirement_id")
    overrides = json.loads(override_file.read_text(encoding="utf-8-sig")) if override_file else {}
    if overrides.keys() - definitions.keys():
        raise ValueError("Override references a requirement ID absent from the v1 configuration")
    rules, semantic_ids, crosswalk = {}, {}, []
    for key, row in definitions.items():
        if families[row["family_id"]]["family"] != row["family"]:
            raise ValueError(f"Requirement belongs to the wrong family: {key}")
        override = overrides.get(key, {})
        expr = override.get("expression")
        if override.keys() - {"expression", "provenance", "model_selectors", "cdd_selectors"}:
            raise ValueError(f"Unsupported override key for {key}")
        if override and not override.get("provenance"):
            raise ValueError(f"Override {key} needs a provenance string")
        if expr:
            validate_expression(expr)
        amended = row | {}
        if "model_selectors" in override:
            amended["pfam_component_selectors"] = ";".join(override["model_selectors"])
        if "cdd_selectors" in override:
            amended["cdd_component_selectors"] = ";".join(override["cdd_selectors"])
        rule = compile_rule(amended, signatures, expr)
        if rule.kind == "functional_signature" and not rule.signature:
            raise ValueError(f"Functional signature {key} is absent from the signature register")
        rules[key] = rule
        signature = (rule.family_id, rule.kind, model(rule.feature), rule.pfam, rule.cdd,
                     rule.minimum, rule.legacy, content(rule.expression))
        primary = semantic_ids.setdefault(signature, key)
        crosswalk.append(dict(requirement_id=key, canonical_requirement_id=primary, previous_rule_id="",
                              relation="IDENTICAL_CONFIGURATION" if primary != key else "CANONICAL_CONFIGURATION",
                              scope="Same family, feature, selectors, expression and evidence scope"))
        for legacy in rule.legacy:
            relation = ("EQUIVALENT_ENDPOINT_FEATURE" if rule.signature == "SIG_ITGA" and legacy == ALPHA
                        else "COMPONENT_OF_SIGNATURE" if rule.kind == "functional_signature"
                        else "RELATED_REVIEW_ONLY")
            crosswalk.append(dict(requirement_id=key, canonical_requirement_id=primary,
                                  previous_rule_id=legacy, relation=relation,
                                  scope="Exact candidate and applicable legacy rule required for evidence reuse"))
    for (protein, req), target in targets.items():
        candidate = candidates[protein]
        if not (target["family_id"] == candidate["family_id"] == rules[req].family_id):
            raise ValueError(f"Candidate/requirement family mismatch: {protein} {req}")
        if target["orthogroup"] != candidate["orthogroup"]:
            raise ValueError(f"Candidate/target orthogroup mismatch: {protein} {req}")
    return data, families, candidates, definitions, rules, targets, crosswalk, overrides


def emit(out, compiled):
    data, families, candidates, definitions, rules, targets, crosswalk, overrides = compiled
    canonical = {r["requirement_id"]: r["canonical_requirement_id"] for r in crosswalk if not r["previous_rule_id"]}
    policy = {
        "version": VERSION, "component_weights": BASE_WEIGHTS, "default_partial_support": .5,
        "claim_declaration": CLAIM_TEXT, "revised_tags": TAGS, "eligibility": ELIGIBILITY,
        "default_target_assessment_state": PENDING, "default_target_applicability": UNRESOLVED,
        "observed_support_uses_applicable_denominator": True,
        "unassessed_and_nonapplicable_scores_are_null": True,
        "pair_specific_support_requires_exact_edge_evidence": True,
        "original_scores_retained": True,
    }
    families_out = [row | dict(legacy_configuration_state=row["configuration_state"],
                    configuration_state=tag(row["configuration_state"]),
                    architecture_metadata=content(architecture_metadata(row["family"])),
                    expectation_provenance=row["reference_scope"]) for row in families.values()]
    req_out = []
    for key, row in definitions.items():
        rule = rules[key]
        req_out.append(row | dict(legacy_state=row["state"], legacy_scoring_eligible=row["scoring_eligible"],
            legacy_notes=row["notes"], notes=row["notes"].replace("No automatic score", "CONTEXTUAL_SCORING_REQUIRED"),
            legacy_assessment_method=row["assessment_method"], state=tag(row["state"]),
            assessment_method=tag(row["assessment_method"]), assessment_state=PENDING,
            requirement_applicability=UNRESOLVED, observed_support_score=None, scoring_resolution="",
            scoring_eligible="", canonical_requirement_id=canonical[key], component=rule.component,
            signature_id=rule.signature, pfam_component_selectors=";".join(rule.pfam),
            cdd_component_selectors=";".join(rule.cdd), logical_expression=content(rule.expression),
            override_provenance=overrides.get(key, {}).get("provenance", ""), **ELIGIBILITY))
    target_out = [row | dict(legacy_applicability=row["applicability"],
        legacy_assessment_state=row["assessment_state"], legacy_scoring_eligible=row["scoring_eligible"],
        applicability=tag(row["applicability"]), assessment_state=PENDING, requirement_applicability=UNRESOLVED,
        scoring_eligible="", observed_support_score=None, scoring_resolution="",
        canonical_requirement_id=canonical[row["requirement_id"]], **ELIGIBILITY) for row in targets.values()]
    candidate_out = [r | dict(legacy_state=r["state"], state=tag(r["state"]),
                     architecture_metadata=content(architecture_metadata(r["family"]))) for r in candidates.values()]
    literature = []
    for r in data["literature"]:
        url = r["url"]
        pmcid = re.search(r"\bPMC\d+\b", url)
        pmid = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", url)
        literature.append(r | dict(literature_class="LIT_INHERITED_REFERENCE", reference_scope="Retained source register",
            review_status=r.get("provenance", ""), doi=url.split("doi.org/",1)[1].rstrip("/") if "doi.org/" in url else "",
            pmid=pmid.group(1) if pmid else "", pmcid=pmcid.group() if pmcid else "", publication_year=""))
    for key, rows in (("families", families_out), ("requirements", req_out), ("targets", target_out),
                      ("candidates", candidate_out), ("signatures", data["signatures"]), ("literature", literature)):
        name = Path(INPUTS[key]).stem + "_v1_1.csv"
        csv_out(out / name, rows)
    csv_out(out / "requirement_crosswalk.csv", crosswalk)
    json_out(out / "blueprint_assessment_policy.json", policy)
    json_out(out / "family_expected_module_library_v1_1.json", {
        "policy": policy, "families": families_out, "requirements": req_out,
        "signatures": data["signatures"], "reference_groups": data["old_library"]["reference_groups"],
        "source_schema_version": "v1", "legacy_policy": data["old_library"]["policy"],
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--overrides", type=Path)
    args = parser.parse_args()
    compiled = load(args.library, args.overrides)
    args.out.mkdir(parents=True, exist_ok=False)
    emit(args.out, compiled)

