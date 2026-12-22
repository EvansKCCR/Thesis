"""Requirement rules and computational scoring for the v1.1 evidence release."""

from collections import Counter
from dataclasses import dataclass
import math
import re


VERSION = "family-requirement-v1.1"
CLAIM = "COMPUTATIONAL_BLUEPRINT_HYPOTHESIS"
CLAIM_TEXT = (
    "The Schisto-Adhesome Atlas represents an evolutionarily informed, computationally evidence-weighted "
    "molecular blueprint of the Schistosoma integrin adhesome. Candidate protein identities, molecular "
    "architectures, functional signatures and proposed molecular relationships are supported at different "
    "levels of computational resolution. Evolutionarily divergent architectures and functional alternatives "
    "are retained as testable molecular hypotheses. The absence of experimental evidence does not "
    "independently prevent computational assessment or evidence weighting. Computational support scores "
    "represent the available evidence for assessed molecular requirements and must not be interpreted as "
    "experimentally calibrated interaction probabilities."
)
TAGS = {
    "REFERENCE_EXPECTATION_DRAFT": "REFERENCE_EXPECTATION_CONFIGURED",
    "REVIEW_REQUIRED": "APPLICABILITY_UNRESOLVED",
    "CONDITIONAL": "CONTEXT_DEPENDENT_REQUIREMENT",
    "NOT_EVALUATED_IN_THIS_RELEASE": "ASSESSMENT_PENDING",
    "NOT_EVALUATED": "NOT_ASSESSED",
    "Configured for review; not newly assessed": "CONFIGURED_ASSESSMENT_PENDING",
    "Manual domain-model/structure mapping required": "DETECTOR_MAPPING_PENDING",
    "No automatic score": "CONTEXTUAL_SCORING_REQUIRED",
}
APPLICABLE = "APPLICABLE"
UNRESOLVED = "APPLICABILITY_UNRESOLVED"
NA = "NOT_APPLICABLE"
PENDING = "ASSESSMENT_PENDING"
SUPPORTED = "CONTEXT_SUPPORTED"
ALTERNATIVE = "ALTERNATIVE_SUPPORTED"
OBSERVED = "OBSERVED_COMPONENT"
PARTIAL = "COMPONENT_SUPPORT"
PRESCREEN = "SEQUENCE_PRESCREEN"
ABSENT = "ASSESSED_PATTERN_NOT_RECOVERED"
CONFLICT = "CONTEXT_CONFLICT"
MIXED = "MIXED_EVIDENCE"
BASE_WEIGHTS = {"architecture": 40, "functional_domain": 35, "sequence": 25}
STATE_VALUES = {SUPPORTED: 1.0, ALTERNATIVE: 1.0, OBSERVED: 1.0, PARTIAL: .5,
                PRESCREEN: .5, ABSENT: 0.0, CONFLICT: 0.0}
COMPONENTS = {
    "expected_module": "architecture",
    "alternative_or_complementary": "architecture",
    "functional_interface_review": "functional_domain",
    "functional_signature": "sequence",
}
ALPHA = "ITGA_GFFKR"
BETA_PROXIMAL = "ITGB_NPXY_PROX"
BETA_DISTAL = "ITGB_NXXY_DIST"
TAIL_RULES = {ALPHA, BETA_PROXIMAL, BETA_DISTAL}
CATALYTIC = {"SIG_EPK", "SIG_GTP", "SIG_PTP", "SIG_PPP", "SIG_PPM", "SIG_RHOGAP",
             "SIG_ARFGAP", "SIG_SEC7", "SIG_TBC", "SIG_CALPAIN", "SIG_CASPASE",
             "SIG_PLDCAT", "SIG_ECM_MET"}
ELIGIBILITY = {
    "assessment_enabled": True,
    "computational_scoring_enabled": True,
    "experimental_scoring_gate": "none",
    "reference_expectation_state": "CONFIGURED",
    "claim_status": CLAIM,
}


def parts(value):
    return [piece.strip() for piece in value.split(";") if piece.strip()]


def model(value):
    value = " ".join(value.strip().casefold().split())
    if re.fullmatch(r"(?:pf|ipr)\d+\.\d+", value):
        return value.split(".")[0]
    return value


def tag(value):
    return TAGS.get(value, value)


def architecture_metadata(family):
    text = family.casefold()
    patterns = {
        "PARTIAL_PROTEIN_MODEL": r"incomplete|fragment|truncat|shortened|tail.only|tail/rod",
        "SUBTYPE_UNRESOLVED": r"unresolved|subtype.uncertain",
        "ALTERNATIVE_ARCHITECTURE": r"lim.less|c1.containing|tail.only|tail/rod|alternative",
        "FUSION_ARCHITECTURE": r"fusion|picot|composite",
        "PSEUDOCATALYTIC_ARCHITECTURE": r"pseudokinase|pseudophosphatase|noncatalytic|integrin.linked kinase|\bilk\b",
    }
    return [name for name, pattern in patterns.items() if re.search(pattern, text)]


def signature_id(requirement, signatures):
    if requirement["requirement_type"] != "functional_signature":
        return ""
    name = requirement["expected_feature"].strip()
    match = re.match(r"SIG_[A-Z0-9_]+", name)
    if match and match.group() in signatures:
        return match.group()
    possible = [key for key, ref in signatures.items()
                if name in {ref["name"], ref["reference_signature"]}
                or name.startswith(ref["name"] + ":") or ref["name"] in name]
    return possible[0] if len(possible) == 1 else ""


def applicability(rule, node, has_observation):
    family = node["putative_audited_family"]
    if node["Node_type"] != "protein":
        return NA, "Nonprotein entity"
    if rule.kind == "alternative_or_complementary":
        return NA, "Optional alternative note retained outside required-score denominators"
    flags = architecture_metadata(family)
    if rule.signature == "SIG_EPK" and (
        "PSEUDOCATALYTIC_ARCHITECTURE" in flags
        or re.search(r"PIKK|phosphatidylinositol|lipid kinase|TOR kinase", family, re.I)
    ):
        return NA, "Conventional active-protein kinase signature inapplicable to this architecture"
    if rule.signature == "SIG_PTP" and "PSEUDOCATALYTIC_ARCHITECTURE" in flags:
        return NA, "Classical active phosphatase signature inapplicable to this architecture"
    if "zasp" in family.casefold() and re.search(r"\bLIM\b|paxillin.*\bLD\b", rule.feature, re.I):
        return NA, "LIM-less ZASP architecture"
    if rule.kind == "functional_interface_review" and not has_observation:
        return UNRESOLVED, "Interface applicability requires mechanism-specific context"
    if has_observation:
        return APPLICABLE, "Explicit family requirement with matching local evidence"
    if {"PARTIAL_PROTEIN_MODEL", "SUBTYPE_UNRESOLVED", "ALTERNATIVE_ARCHITECTURE", "FUSION_ARCHITECTURE"}.intersection(flags):
        return UNRESOLVED, "Retained region or architecture-specific applicability unresolved"
    return APPLICABLE, "Configured requirement for the audited family category"


@dataclass(frozen=True)
class Rule:
    identifier: str
    family_id: str
    kind: str
    feature: str
    signature: str
    pfam: tuple
    cdd: tuple
    minimum: int
    legacy: tuple
    expression: dict

    @property
    def component(self):
        return COMPONENTS[self.kind]


def compile_rule(row, signatures, expression=None):
    signature = signature_id(row, signatures)
    pfam = tuple(sorted({model(x) for x in parts(row["pfam_component_selectors"])}))
    cdd = tuple(sorted({model(x) for x in parts(row["cdd_component_selectors"])}))
    minimum = int(row["minimum_loci"] or 1)
    if minimum < 1:
        raise ValueError(f"Invalid locus count in {row['requirement_id']}")
    method = "ANY_OF"
    terms = list(pfam + cdd)
    if minimum > 1:
        method = "AT_LEAST_N"
    if row["requirement_type"] == "alternative_or_complementary":
        method = "OPTIONAL"
    if signature == "SIG_ITGA":
        method, terms = "TOPOLOGY_COMPATIBLE", [ALPHA]
    if signature == "SIG_ITGB":
        method, terms = "ORDERED", [BETA_PROXIMAL, BETA_DISTAL]
    if signature in CATALYTIC:
        method, terms = "SAME_DOMAIN", parts(row["rule_crosswalk"])
    default = {"operator": method, "selectors": terms, "minimum_loci": minimum,
               "reference_provenance": "library_reference_expectation"}
    return Rule(row["requirement_id"], row["family_id"], row["requirement_type"],
                row["expected_feature"], signature, pfam, cdd, minimum,
                tuple(parts(row["rule_crosswalk"])), expression or default)


def physical_loci(records):
    """Cluster mostly overlapping alternative models without chaining adjacent components."""
    groups = []
    for record in sorted(records, key=lambda r: (r["start"], r["end"], r["model"], r["source"])):
        start, end = record["start"], record["end"]
        for group in groups:
            a, b = group[0]["start"], group[0]["end"]
            overlap = min(end, b) - max(start, a) + 1
            if overlap > 0 and overlap / min(end - start + 1, b - a + 1) >= .5:
                group.append(record)
                break
        else:
            groups.append([record])
    return groups


def select_multiplicity(groups, count):
    """Select distinct non-overlapping loci; resolve broad envelopes conservatively."""
    def representative(group):
        return min(group, key=lambda r: (r["resolution"] != "COMPONENT_SPECIFIC_MODEL",
                                         r["end"] - r["start"], r["start"], r["model"]))
    candidates = [(representative(group), group) for group in groups]
    selected = []
    end = 0
    for record, group in sorted(candidates, key=lambda x: (x[0]["end"], x[0]["start"])):
        if record["start"] > end:
            selected.append(group)
            end = record["end"]
    return selected, len(selected) >= count


def logical_value(expression, facts, architecture=(), role=""):
    """Tri-state structured requirements. Unknown evidence stays unknown."""
    op = expression["operator"]
    selectors = expression.get("selectors", [])
    if op == "OPTIONAL":
        return None
    if op == "CONDITIONAL_ON_ROLE" and role != expression["role"]:
        return None
    if op == "CONDITIONAL_ON_ARCHITECTURE" and expression["architecture"] not in architecture:
        return None
    if "then" in expression:
        return logical_value(expression["then"], facts, architecture, role)
    children = [logical_value(x, facts, architecture, role) if isinstance(x, dict) else facts.get(x)
                for x in selectors]
    if not children:
        return None
    if op == "ANY_OF":
        return True if True in children else None if None in children else False
    if op == "AT_LEAST_N":
        n = expression["minimum_loci"]
        found = sum(value is True for value in children)
        return True if found >= n else None if found + children.count(None) >= n else False
    if op in {"ALL_OF", "ORDERED", "SAME_DOMAIN", "SAME_REGION", "TOPOLOGY_COMPATIBLE"}:
        gate = True if op == "ALL_OF" else facts.get(op)
        return False if False in children or gate is False else None if None in children or gate is None else True
    raise ValueError(f"Unsupported requirement operator {op}")


def resolve(observations, absence=False):
    """Resolve by physical locus before combining support and contradictory evidence."""
    by_locus = {}
    for record in observations:
        key = (record.get("start"), record.get("end"), record.get("mechanism", ""))
        by_locus.setdefault(key, set()).add(record["state"])
    supported = set()
    conflict = False
    for states in by_locus.values():
        if CONFLICT in states:
            conflict = True
            continue
        supported.update(states & (STATE_VALUES.keys() - {ABSENT, CONFLICT}))
    priority = next((state for state in (SUPPORTED, ALTERNATIVE, OBSERVED, PARTIAL, PRESCREEN)
                     if state in supported), None)
    if conflict and priority:
        return MIXED, STATE_VALUES[priority]
    if conflict:
        positive_at_conflict = any(CONFLICT in values and (values & {SUPPORTED, ALTERNATIVE, OBSERVED, PARTIAL, PRESCREEN})
                                   for values in by_locus.values())
        return (MIXED, None) if positive_at_conflict else (CONFLICT, 0.0)
    if priority:
        return priority, STATE_VALUES[priority]
    if absence or any(r["state"] == ABSENT for r in observations):
        return ABSENT, 0.0
    return PENDING, None


def component_score(rows, partial=.5):
    rows = list(rows)
    applicable = [r for r in rows if r["requirement_applicability"] == APPLICABLE]
    assessed = [r for r in applicable if r["observed_support_score"] is not None]
    total = sum(r["requirement_weight"] for r in applicable)
    evaluated = sum(r["requirement_weight"] for r in assessed)
    weighted = sum(r["requirement_weight"] * (
        partial if r["scoring_resolution"] in {PARTIAL, PRESCREEN} else r["observed_support_score"]
    ) for r in assessed)
    state_counts = Counter(r["assessment_state"] for r in rows)
    return {
        "configured": len(rows), "applicable": len(applicable),
        "non_applicable": sum(r["requirement_applicability"] == NA for r in rows),
        "unresolved_applicability": sum(r["requirement_applicability"] == UNRESOLVED for r in rows),
        "assessed": len(assessed), "unassessed_applicable": len(applicable) - len(assessed),
        "positive": sum(r["observed_support_score"] == 1 for r in assessed),
        "partial": sum(0 < r["observed_support_score"] < 1 for r in assessed),
        "assessed_non_recoveries": state_counts[ABSENT], "conflicting": state_counts[CONFLICT] + state_counts[MIXED],
        "normalized_support": weighted / evaluated if evaluated else None,
        "coverage": evaluated / total if total else None,
        "observed_fraction": weighted / total if evaluated else None,
        "applicable_requirement_weight": total, "assessed_requirement_weight": evaluated,
        "observed_requirement_weight": weighted,
    }


def node_score(rows, weights=BASE_WEIGHTS, partial=.5):
    components = {k: component_score((r for r in rows if r["component"] == k), partial) for k in weights}
    capacity = sum(weights[k] for k, c in components.items() if c["applicable"])
    assessed = sum(weights[k] * (c["coverage"] or 0) for k, c in components.items())
    observed = sum(weights[k] * (c["observed_fraction"] or 0) for k, c in components.items())
    return {
        "components": components, "capacity": capacity, "assessed_capacity": assessed,
        "observed": observed if assessed else None, "normalized": 100 * observed / assessed if assessed else None,
        "coverage": assessed / capacity if capacity else None,
    }


def valid_score(value):
    return value is None or (math.isfinite(value) and 0 <= value <= 1)

