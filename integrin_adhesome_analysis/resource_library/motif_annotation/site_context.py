"""Coordinate and family gates shared by canonical and evolutionary motif scans."""

from collections import defaultdict
import csv
import hashlib
import json
import re

import curated_annotation


POLICY_VERSION = "2.0"
AA = "ACDEFGHIKLMNPQRSTVWY"
TOPOLOGY = {"predicted_inside", "predicted_outside", "transmembrane", "signal_peptide",
            "cytoplasmic_tail", "unknown_topology", "predicted_mature_chain"}
ALPHA_CORE = re.compile(r"G[FY][FY][" + AA + r"][RK]")
BETA_CORE = re.compile(r"N[PA][" + AA + r"][YF]")
BETA_DISTAL = re.compile(r"N[" + AA + r"]{2}[YF]")


def label(value):
    return str(value).replace("_", " ").strip()


def load_policy(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["version"] != POLICY_VERSION:
        raise ValueError(f"Unsupported motif context policy: {path}")
    for entry in data["canonical_groups"]:
        entry["match"] = re.compile(entry["match"], re.I)
    for criteria in data["contexts"].values():
        for key in ("family", "module", "site_domain", "architecture", "before_domain"):
            if key in criteria:
                criteria[key] = re.compile(criteria[key], re.I)
    data["role_families"] = {role: re.compile(pattern, re.I) for role, pattern in data["role_families"].items()}
    data["curated_role_aliases"] = [(re.compile(item["source"], re.I), re.compile(item["family"], re.I))
                                    for item in data.get("curated_role_aliases", ())]
    return data


def catalogue_rules(rules, policy, variant_path):
    """Adapt network feature definitions for the normal motif scanner."""
    result = []
    for rule in rules:
        signature = " ".join(str(rule.get(key, "")) for key in ("motif_name", "source_class_ids", "source_row_ids"))
        context = next((item["context"] for item in policy["canonical_groups"] if item["match"].search(signature)),
                       "explicit_site")
        result.append(rule | {"context": context, "origin": "canonical", "variant_id": "", "parent_rule_id": ""})
    collagen = next((r for r in result if r["context"] == "collagen_ger"), None)
    if collagen:
        pattern = f"G[{AA}]PGER"
        result.append(collagen | dict(rule_id="COLLAGEN_GXPGER_PRECURSOR", motif_name="Collagen GxPGER precursor",
            regex_python=pattern, compiled=re.compile(pattern), regex_sha256=hashlib.sha256(pattern.encode()).hexdigest(),
            source_url="https://doi.org/10.1074/jbc.275.1.35", overlap_group="collagen_ger"))
    if variant_path is None:
        return result
    ids = {rule["rule_id"] for rule in result}
    with variant_path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            variant, parent = row["variant_id"], row["parent_rule_id"]
            if variant in ids or parent not in policy["variant_contexts"]:
                raise ValueError(f"Duplicate or unconfigured evolutionary motif: {variant} ({parent})")
            ids.add(variant)
            compiled = re.compile(row["regex"])
            if compiled.match(""):
                raise ValueError(f"Empty evolutionary motif: {variant}")
            result.append(dict(rule_id=variant, motif_name=row["region"], regex_python=row["regex"], compiled=compiled,
                scan_scope="adhesion_associated", context=policy["variant_contexts"][parent], role=row["role"],
                origin="evolutionary_library", variant_id=variant, parent_rule_id=parent,
                feature_type=row["feature_type"], overlap_group=parent, source_row_ids=variant,
                context_requirements=row["acceptance_context"], interpretation=row["retention_policy"],
                sequence_bearer=row["role"], binding_reader="", evidence_basis=row["provenance"],
                evidence_status=row["evolutionary_validation"]))
    return result


def eligible(rule, criteria, family, modules, regions, policy):
    bearer = criteria.get("family")
    module = criteria.get("module")
    if (bearer or module) and not (bearer and bearer.search(family) or module and module.search(modules)):
        return False
    if rule.get("role", "").startswith("CURATED_FAMILY:"):
        curated = label(rule["role"].split(":", 1)[1])
        if curated.casefold() != family.casefold() and not any(
                source.search(curated) and bearer_alias.search(family)
                for source, bearer_alias in policy["curated_role_aliases"]):
            return False
    role = policy["role_families"].get(rule.get("role"))
    if role and not role.search(family):
        return False
    arch = criteria.get("architecture")
    return not arch or any(arch.search(name) for name, _, _ in regions)


def compartment(start, end, topology, ctx):
    hits = {name for name, left, right in topology if start <= right and left <= end}
    if hits & {"transmembrane", "signal_peptide"}:
        return "blocked"
    if "predicted_outside" in hits and hits & {"predicted_inside", "cytoplasmic_tail"}:
        return "blocked"
    if any(start < left <= end or start <= right < end
           for name, left, right in topology if name in {"predicted_outside", "predicted_inside"}):
        return "blocked"
    if "predicted_inside" in hits or "cytoplasmic_tail" in hits:
        return "inside"
    # All-O globular DeepTMHMM predictions do not establish extracellular location.
    membrane = any(name == "transmembrane" for name, _, _ in topology)
    if membrane:
        return "outside" if "predicted_outside" in hits else "unknown"
    localization = str(ctx.get("deeploc_localizations", "")).casefold()
    extra = bool(re.search(r"\bextracellular\b|\bsecreted\b", localization))
    inside = bool(re.search(r"\bcytoplasm\b|\bcytosol\b|\bnucleus\b", localization))
    mature = "predicted_mature_chain" in hits or (
        ctx.get("verification") == "exact_topology_sequence" and
        any(name == "signal_peptide" and right < start for name, _, right in topology)
    )
    if mature and ctx.get("signalp_prediction") != "OTHER" and not (inside and not extra):
        return "outside"
    if extra != inside:
        return "outside" if extra else "inside"
    return "unknown"


def site_candidate(rule, seq, start, end, peptide, ctx):
    if rule.get("parent_rule_id") == "ITGA_GFFKR" and len(peptide) > 5:
        core = ALPHA_CORE.search(peptide)
        if core is None:
            return None
        return start + core.start(), start + core.end() - 1, core.group()
    if rule.get("parent_rule_id") == "ITGB_TM_TAIL":
        tail = ctx["tail"]
        if not tail or not start < tail[0] <= end:
            return None
        return tail[0], end, seq[tail[0]-1:end]
    return start, end, peptide


def assess_site(rule, criteria, start, end, seq, context, reviewed):
    topology, domains, tail = context["topology"], context["domains"], context["tail"]
    side = compartment(start, end, topology, context["localization"])
    if side == "blocked" or any(row["status"] == "contradicted" for row in reviewed):
        return "conflict"
    supported = [row for row in reviewed if row["status"] == "supported"]
    if criteria.get("verified_site"):
        # Unmapped library classes need documented site context, including a
        # compartment that agrees with the candidate's predictions.
        text = " ".join(str(rule.get(key, "")) for key in ("context_requirements", "sequence_bearer")).casefold()
        expected = "outside" if re.search(r"\bextracellular\b|\bsecreted\b", text) else "inside" if (
            re.search(r"\bcytoplas|cytosol|intracellular", text)) else ""
        accepted = {f"site_context_{side}", f"compartment_{side}", f"region_{side}"}
        if side == "unknown" or expected and side != expected or not any(
                row["criterion"].casefold() in accepted for row in supported):
            return "missing_context"
        return "context_supported_candidate"
    target_side = criteria.get("side")
    if (target_side == "tail" and not (tail and tail[0] <= start <= end <= tail[1])
            or target_side in {"inside", "outside"} and side != target_side):
        return "missing_context" if side == "unknown" else "compartment_conflict"
    if criteria.get("tail_max_offset") and start - tail[0] + 1 > criteria["tail_max_offset"]:
        return "position_conflict"
    domain = criteria.get("site_domain")
    if domain and not any(domain.search(name) and left <= start <= end <= right for name, left, right in domains):
        return "missing_domain_region"
    before = criteria.get("before_domain")
    if before and not end < min((left for name, left, _ in domains if before.search(name)), default=0):
        return "position_conflict"
    if criteria.get("outside_fold") and any(start <= right and left <= end for _, left, right in domains):
        return "domain_overlap"
    if start > len(seq) * criteria.get("first_fraction", 1.0) or end < len(seq) * (1 - criteria.get("last_fraction", 1.0)):
        return "position_conflict"
    parent = rule.get("parent_rule_id")
    if parent in {"ITGB_NPXY_PROX", "ITGB_NXXY_DIST"}:
        proximal = BETA_CORE.search(seq, tail[0] - 1, tail[1])
        if parent == "ITGB_NPXY_PROX" and (not proximal or start != proximal.start() + 1):
            return "position_conflict"
        if parent == "ITGB_NXXY_DIST" and (not proximal or start <= proximal.end() or
                not BETA_DISTAL.fullmatch(seq[start-1:end]) or not re.search("[ST]", seq[max(proximal.end(), start-71):start-1])):
            return "position_conflict"
    if criteria.get("paired_rgd"):
        paired = any(left > end and re.search("RGD", seq[left-1:right]) and
                     compartment(left, right, topology, context["localization"]) == "outside"
                     for name, left, right in domains if domain.search(name))
        if not paired:
            return "missing_paired_site"
    return "context_supported_candidate" if supported else "context_compatible_candidate"


def organize_regions(regions):
    topology = [(n, a, b) for n, a, b in regions if n in TOPOLOGY]
    domains = [(n, a, b) for n, a, b in regions if n not in TOPOLOGY]
    tails = {(a, b) for n, a, b in topology if n == "cytoplasmic_tail"}
    return {"topology": topology, "domains": domains, "tail": next(iter(tails)) if len(tails) == 1 else None}
