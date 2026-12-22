"""Published table projection for the family-requirement release."""

import json

from build_family_requirement_assessment import content
from family_requirement_policy import ALPHA, ALTERNATIVE, SUPPORTED


NODE_FILE = "schistosoma_adhesome_node_evidence.csv"
FEATURE_FILE = "edge_feature_evidence.csv"
EDGE_FILE = "schistosoma_adhesome_proposed_edges.csv"
SUPPORTED_TAIL_STATES = {SUPPORTED, ALTERNATIVE}
RESOLVED_TAIL_GATES = {"region:NOT_EVALUATED", "topology:NOT_EVALUATED"}

# The reviewed publication schema retains reference scores and current
# requirement evidence. Omitted prior fields remain in the source tables.
RETAINED_FIELDS = {
NODE_FILE: """
protein_id Species Node_type Orthogroup protein_name putative_audited_family Length_aa
Current_adhesome_tier Current_final_selection Library_grade Library_assignment_confidence Network_role
Primary_functional_branch Classification_confidence Review_status Architecture_status
Missing_domain_review Pfam_architecture CDD_architecture Taxonomic_class Reference_support
DeepLoc DeepTMHMM SignalP Batch3_DeepLoc_Cytoplasm Batch3_DeepLoc_Extracellular Batch3_topology_mapping
Batch3_TM_count Batch3_coordinate_valid Batch4_motif_export_coverage Batch4_verified_motif_records
Batch4_distinct_motif_intervals Batch4_motif_ID_counts
Node_membership Source_library Node_claim_status Source_URL Degree
Architecture_points_40 Functional_domain_points_35 Sequence_motif_points_25 Current_evidence_floor_75
Potential_score_after_sequence_check_100 Observed_node_score_0_100 Blueprint_node_score_0_100
Blueprint_sequence_component_25 Atlas_architecture_points_40 Atlas_domain_points_35 Atlas_sequence_points_25
Atlas_node_score_0_100 Atlas_node_observed_support_0_100 Atlas_node_assessment_coverage
""",
FEATURE_FILE: """
Edge_ID Template_ID Endpoint protein_id Requirement Observation
Evo_feature_score Evo_loci Evo_missing_gates Batch3_topology_state Batch3_topology_observation
Batch4_motif_requirement_state Batch4_motif_loci
Blueprint_feature_support_0_1 Atlas_feature_support_0_1 Atlas_feature_state
""",
EDGE_FILE: """
Edge_ID Species Template_ID Source_protein_id Source_protein_name Source_orthogroup Source_family
Target_protein_id Target_protein_name Target_orthogroup Target_family Source_node_type Target_node_type
Source_role Target_role Interaction_type Mechanism Complementary_features_to_validate Evidence_origin Source_url
Edge_confidence Edge_floor_estimate_0_100 Source_node_floor Target_node_floor Alternative_A_count Alternative_B_count
Alternative_A_IDs Alternative_B_IDs Biological_scope Atlas_claim_status Interface_resolution
Edge_direction_meaning Pair_evidence_scope Current_pair_evidence_state Blueprint_edge_score_0_100
Atlas_edge_score_0_100 Atlas_edge_observed_support_0_100 Atlas_endpoint_coverage
""",
}
ALIASES = {
    NODE_FILE: {
        "FRE_family_identity": "putative_audited_family",
        "FRE_observed_pfam_architecture": "Pfam_architecture",
        "FRE_observed_cdd_architecture": "CDD_architecture",
        "Batch3_DeepLoc_Localizations": "DeepLoc",
        "Batch3_DeepTMHMM_summary": "DeepTMHMM",
        "Batch3_SignalP_prediction": "SignalP",
        "Batch3_prior_node_score": "Blueprint_node_score_0_100",
    },
    FEATURE_FILE: {
        "Prior_Observation": "Observation",
        "Batch2_prior_feature_support": "Blueprint_feature_support_0_1",
        "Batch3_prior_feature_support": "Blueprint_feature_support_0_1",
        "Atlas_prior_feature_support": "Blueprint_feature_support_0_1",
    },
    EDGE_FILE: {
        "FRE_mechanism": "Interaction_type",
        "Batch2_prior_edge_score": "Blueprint_edge_score_0_100",
        "Batch3_prior_edge_score": "Blueprint_edge_score_0_100",
        "Batch3_topology_supported_requirements": "FRE_topology_context_supported_requirements",
    },
}
RETIRED_FIELDS = {
    NODE_FILE: {"Experimental_scoring_gate"},
    FEATURE_FILE: {"Experimental_scoring_gate", "FRE_experimental_scoring_gate",
                   "Evo_network_eligible", "FRE_legacy_eligibility"},
    EDGE_FILE: {"Experimental_scoring_gate", "FRE_experimental_scoring_gate", "Curation_gate"},
}

def published_columns(filename, columns):
    """Select the published schema while keeping the source column order."""
    if filename not in RETAINED_FIELDS:
        return list(columns)
    retained = set(RETAINED_FIELDS[filename].split())
    aliases = ALIASES[filename]
    retired = RETIRED_FIELDS[filename]
    return [col for col in columns if col in retained or
            (col.startswith("FRE_") and col not in aliases and col not in retired)]


def _without_resolved_bearer_flag(value):
    tags = value.split(";")
    if "context_compatible" in tags and "family_bearer_conflict" in tags:
        return ";".join(tag for tag in tags if tag != "family_bearer_conflict")
    return value


def _clear_resolved_alpha_warnings(row, counts):
    if row.get("Requirement") != ALPHA or row.get("FRE_assessment_state") not in SUPPORTED_TAIL_STATES:
        return
    evidence = json.loads(row.get("FRE_observation_sources") or "[]")
    verified = [site for site in evidence if site.get("evidence_type") == "sequence_topology"
                and site.get("region") == "post-TM cytosolic tail"
                and site.get("state") in SUPPORTED_TAIL_STATES]
    if not verified:
        return

    changed = 0
    for site in verified:
        for ref in site.get("returned_motif_refs", []):
            status = ref.get("state", "")
            cleaned = _without_resolved_bearer_flag(status)
            if cleaned != status and ref.get("tier") != "context_conflict":
                ref["state"] = cleaned
                changed += 1
    if changed:
        row["FRE_observation_sources"] = content(evidence)
        counts["resolved_integrin_alpha_source_flags"] += changed

    if "Batch4_motif_loci" in row:
        saved = json.loads(row["Batch4_motif_loci"] or "[]")
        valid = {(site["start"], site["end"]) for site in verified}
        changed = 0
        for locus in saved:
            if (locus["start"], locus["end"]) not in valid:
                continue
            for ref in locus.get("export_records", []):
                status = ref.get("export_context", "")
                cleaned = _without_resolved_bearer_flag(status)
                if cleaned != status and "mixed Stage 1 bearer flag resolved" in ref.get("basis", ""):
                    ref["export_context"] = cleaned
                    changed += 1
        if changed:
            row["Batch4_motif_loci"] = content(saved)
            counts["resolved_integrin_alpha_batch_flags"] += changed

    if "Evo_missing_gates" in row:
        missing = json.loads(row["Evo_missing_gates"] or "[]")
        remaining = [flag for flag in missing if flag not in RESOLVED_TAIL_GATES]
        if remaining != missing:
            row["Evo_missing_gates"] = content(remaining)
            counts["resolved_alpha_region_or_topology_flags"] += len(missing) - len(remaining)


def published_row(filename, row, columns, cleared_warnings):
    result = {column: row[column] for column in columns}
    if filename == FEATURE_FILE:
        # A historical zero on an unassessed PAIR row means unavailable, not a
        # completed negative relational result. Keep it null in every projection.
        if (result.get("Endpoint") == "PAIR"
                and row.get("Atlas_assessed", "").strip().casefold() not in {"true", "1"}):
            for field in ("Blueprint_feature_support_0_1", "Atlas_feature_support_0_1"):
                if field in result:
                    result[field] = ""
        _clear_resolved_alpha_warnings(result, cleared_warnings)
    return result

