"""Traceable reviewed and alignment-discovered alternatives for the v2 motif atlas."""
from collections import Counter, defaultdict
import math

from evolutionary import STANDARD_AA, region_checks, reviewed_checks, verify_alignments
from evolutionary_motif_scanner import apply_checks, evidence_flag, interval_checks, read_tsv


REVIEW_COLUMNS = (
    "protein_id", "rule_id", "start_aa", "end_aa", "matched_sequence", "reference_id",
    "reference_site", "alignment_id", "evidence_type", "rationale",
)
CONTEXT_COLUMNS = {
    "region_supported": "region",
    "architecture_supported": "family_architecture",
    "topology_supported": "topology",
    "functional_site_supported": "functional_site",
    "accessibility_supported": "accessibility",
}


def reviewed_sites(path, sequences, targets):
    for line, row in enumerate(read_tsv(path, REVIEW_COLUMNS), 2):
        key = row["protein_id"], row["rule_id"]
        if not all((row.get(k) or "").strip() for k in REVIEW_COLUMNS):
            raise ValueError(f"{path}:{line}: incomplete reviewed site provenance")
        kind = row["evidence_type"].upper()
        if kind not in ("ALIGNMENT_RESCUED", "STRUCTURAL_ANALOGUE"):
            raise ValueError(f"{path}:{line}: invalid rescue evidence type")
        start, end = int(row["start_aa"]), int(row["end_aa"])
        fragment = row["matched_sequence"].upper()
        seq = sequences.get(key[0], "")
        if key not in targets or not 1 <= start <= end <= len(seq) or seq[start-1:end] != fragment:
            raise ValueError(f"{path}:{line}: reviewed site does not match a scanned protein/rule and its sequence")
        similarity = float(row.get("sequence_similarity") or 1)
        if not math.isfinite(similarity) or not 0 <= similarity <= 1:
            raise ValueError(f"{path}:{line}: sequence similarity must be a fraction")
        yield key, start, end, fragment, dict(row, source=f"{path}:{line}", match_class=kind,
                                              sequence_evidence_component=similarity)


def discovered_sites(groups, seeds, role_by_target, sequences, policy):
    classes = [set(x) for x in policy["evolutionary_evidence_retention"]["automatic_aligned_discovery"]["chemistry_classes"]]
    for group in groups:
        columns, aligned = group["columns"], group["aligned"]
        for seed in seeds:
            protein, rule = seed["protein_id"], seed["parent_rule_id"]
            if protein not in columns:
                continue
            role = role_by_target[protein, rule]
            members = [p for p in columns if role_by_target.get((p, rule)) == role]
            species = Counter(group["members"][p]["species"] for p in members)
            if group["subgroup"] in ("", "unassigned") and any(n > 1 for n in species.values()):
                continue
            start_col, end_col = (columns[protein].get(seed[k]) for k in ("start_aa", "end_aa"))
            if start_col is None or end_col is None:
                continue
            ref = aligned[protein][start_col-1:end_col].replace(".", "-")
            for other in members:
                if other == protein:
                    continue
                segment = aligned[other][start_col-1:end_col].replace(".", "-")
                fragment = segment.replace("-", "")
                if not fragment or set(fragment) - STANDARD_AA:
                    continue
                positions = [pos for pos, col in columns[other].items() if start_col <= col <= end_col]
                comparable = [(a, b) for a, b in zip(ref, segment) if (a, b) != ("-", "-")]
                similarity = sum(a == b or any(a in c and b in c for c in classes) for a, b in comparable) / len(comparable)
                identity = sum(a == b for a, b in comparable) / len(comparable)
                start, end = positions[0], positions[-1]
                if sequences[other][start-1:end] != fragment:
                    raise ValueError("Discovered alignment segment disagrees with the candidate sequence")
                yield (other, rule), start, end, fragment, {
                    "reference_id": protein, "reference_site": f"{seed['start_aa']}-{seed['end_aa']}",
                    "alignment_id": group["alignment"], "alignment_sha256": group["alignment_sha256"],
                    "subgroup": group["subgroup"], "sequence_identity": identity,
                    "sequence_evidence_component": similarity, "match_class": "ALIGNMENT_SIMILARITY_CANDIDATE",
                    "rationale": "Verified same-role alignment segment mapped from a context-supported sequence hit",
                    "seed_variant": seed["variant_id"],
                }


def add_alternatives(loci, literal_hits, spec, policy, sequences, contexts, mapping, regions, reviewed,
                     alignment_groups, rescue_path, discover):
    if not (rescue_path or discover):
        return
    targets = {}
    roles = {}
    seen = set()
    rules = {r["rule_id"]: r for r in spec["rules"]}
    variants = {v["variant_id"]: v for v in spec["evolutionary_motif_library"]}
    for locus in loci:
        key = locus["protein_id"], locus["parent_rule_id"]
        targets.setdefault(key, locus)
        roles[key] = locus["candidate_role"]
        seen.update((*key, h["start"], h["end"]) for h in locus["regex_hits"])
    candidates = list(reviewed_sites(rescue_path, sequences, targets))
    if discover:
        groups = verify_alignments(alignment_groups, sequences, mapping, rules)
        seeds = [r for r in literal_hits if r["network_eligible"] and r["regex_observed"]]
        candidates.extend(discovered_sites(groups, seeds, roles, sequences, policy))
    numbers = defaultdict(int)
    for key, start, end, fragment, evidence in candidates:
        conflict_key = *key, start, end
        automatic = evidence["match_class"] == "ALIGNMENT_SIMILARITY_CANDIDATE"
        if automatic and conflict_key in seen:
            continue
        seen.add(conflict_key)
        protein, rule = key
        seq = sequences[protein]
        numbers[key] += 1
        template = targets[key]
        variant = variants.get(evidence.get("seed_variant"), {})
        if not variant:
            variant = next((v for v in variants.values() if (v["parent_rule_id"], v["role"]) == (rule, roles[key])), {})
        variant_id = f"{'ALIGNED' if automatic else 'REVIEWED'}_{numbers[key]}"
        hit = dict(variant_id=variant_id, start=start, end=end, residues=fragment,
                   feature_group=variant.get("feature_group", rule.lower()), feature_type=variant.get("feature_type", rules[rule]["feature_type"]),
                   region_types=[evidence["region_type"]] if evidence.get("region_type") else variant.get("region_types", []),
                   scoring_mode="contextual", provenance=evidence.get("source", "verified_alignment_discovery"),
                   alternative_site=evidence, match_class=evidence["match_class"],
                   sequence_evidence_component=evidence["sequence_evidence_component"])
        checks = region_checks(rule, seq, contexts.get(protein, {}), start, end, policy, alternative=True)
        trace = reviewed_checks(reviewed, protein, rule, seq, checks, start, end)
        curated, sources = interval_checks(rule, hit, regions.get(protein, []), seq, policy["deterministic_evolutionary_scoring"])
        apply_checks(checks, curated)
        apply_checks(checks, {v: evidence_flag(evidence.get(k)) for k, v in CONTEXT_COLUMNS.items()})
        if checks.get("region") == "pass" and rule in ("ITGA_FG_GAP", "ITGB_BETA_I", "ITGB_MIDAS") and curated.get("domain_region") == "pass":
            apply_checks(checks, {"domain_region": "pass"})
        if rule == "ITGB_NXXY_DIST" and not automatic and checks.get("functional_site") == "pass":
            apply_checks(checks, {"distal_spacing": "pass"})
        hit.update(context_checks=checks, interval_sources=sources, reviewed_evidence=trace)
        loci.append(dict(template, start_aa=start, end_aa=end, matched_sequence=fragment, variant_id=variant_id,
                         locus_id=f"{protein}:{rule}:{start}-{end}", feature_types=[hit["feature_type"]],
                         regex_hits=[], alternative_hits=[hit], alignment_support=[], homologous_alignment_position=[],
                         scoring_eligible=False, motif_conservation_status="NOT_EVALUATED", alignment_rescue_proposals=[],
                         context_checks=checks, evaluation_status="CONTRADICTED" if "fail" in checks.values() else "PRESCREEN_ONLY"))
