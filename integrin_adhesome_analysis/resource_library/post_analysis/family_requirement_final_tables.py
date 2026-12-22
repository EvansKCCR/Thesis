"""Publish the compact audited network alongside the detailed evaluator release."""

from collections import Counter, defaultdict
import hashlib
import json
import math
import re

from build_family_requirement_assessment import content, csv_out, json_out
from family_requirement_policy import ABSENT, ALTERNATIVE, BASE_WEIGHTS, CONFLICT, MIXED, PARTIAL, PENDING, PRESCREEN, SUPPORTED
from family_requirement_projection import EDGE_FILE, FEATURE_FILE, NODE_FILE, published_row
from family_requirement_sources import coordinates, digest, read_rows


NODE_ALIASES = {
    "topology_mapping": "Batch3_topology_mapping",
    "TM_count": "Batch3_TM_count",
    "coordinate_valid": "Batch3_coordinate_valid",
    "motif_export_coverage": "Batch4_motif_export_coverage",
    "verified_motif_records": "Batch4_verified_motif_records",
    "distinct_motif_intervals": "Batch4_distinct_motif_intervals",
    "motif_ID_counts": "Batch4_motif_ID_counts",
    "expected_modules": "Expected_modules",
    "observed_domains_short": "Observed_domains_short",
    "context_compatible_slim_sites": "Detected_context_compatible_SLIM_sites",
    "observed_catalytic_signature_rules": "Observed_catalytic_signature_rules",
    "domain_architecture_supported_rules": "Domain_architecture_supported_rules",
    "observed_region_topology_rules": "Observed_region_topology_rules",
    "rules_with_no_qualifying_pattern": "Rules_with_no_qualifying_pattern",
    "rules_not_evaluated": "Rules_not_evaluated",
}
NODE_FIELDS = (
    "protein_id Species Review_status Orthogroup protein_name putative_audited_family Length_aa Current_adhesome_tier "
    "Current_final_selection Library_grade Library_assignment_confidence Network_role Node_type Primary_functional_branch "
    "Classification_confidence Architecture_status Missing_domain_review Pfam_architecture CDD_architecture Taxonomic_class "
    "Reference_support DeepLoc DeepTMHMM SignalP Node_membership Degree Node_claim_status topology_mapping TM_count "
    "coordinate_valid motif_export_coverage verified_motif_records distinct_motif_intervals motif_ID_counts expected_modules "
    "observed_domains_short detected_motif_rule_ids observed_motif_loci context_compatible_slim_sites "
    "observed_catalytic_signature_rules domain_architecture_supported_rules observed_region_topology_rules "
    "rules_with_no_qualifying_pattern rules_not_evaluated context_supported_locus_count sequence_prescreen_locus_count "
    "architecture_points_40 functional_domain_points_35 sequence_motif_points_25 node_score_0_100 node_score_coverage_0_1"
).split()
EDGE_FIELDS = (
    "Edge_ID Species Template_ID Source_protein_id Source_protein_name Source_orthogroup Source_family Target_protein_id "
    "Target_protein_name Target_orthogroup Target_family Interaction_type Mechanism Complementary_features_to_validate "
    "Edge_confidence Alternative_A_count Alternative_B_count Alternative_A_IDs Alternative_B_IDs Biological_scope "
    "Source_node_type Target_node_type Source_role Target_role Interface_resolution Current_pair_evidence_state "
    "endpoint_support_score_0_100 endpoint_support_coverage_0_1 pair_specific_support_score_0_100 pair_evidence_status"
).split()
FEATURE_ALIASES = {
    "domain_hits": "Batch1_domain_hits",
    "domain_component_support": "Batch1_domain_component_support",
    "superfamily_hits": "Batch2_superfamily_hits",
    "superfamily_component_support": "Batch2_superfamily_component_support",
    "topology_state": "Batch3_topology_state",
    "topology_observation": "Batch3_topology_observation",
    "motif_requirement_state": "Batch4_motif_requirement_state",
    "motif_loci": "Batch4_motif_loci",
    "context_supported_site_count": "Batch4_context_supported_site_count",
    "prescreen_site_count": "Batch4_prescreen_site_count",
    "conflicting_site_count": "Batch4_conflicting_site_count",
}
FEATURE_FIELDS = ("Edge_ID Template_ID Endpoint protein_id Requirement Observation feature_support_0_1 feature_state "
                  "Evo_loci Evo_missing_gates Evo_network_eligible").split() + list(FEATURE_ALIASES)
POINT_FIELDS = {
    "architecture": ("architecture_points_40", "FRE_architecture_points_40",
                     ("Architecture_points_40", "Atlas_architecture_points_40")),
    "functional_domain": ("functional_domain_points_35", "FRE_functional_domain_points_35",
                          ("Atlas_domain_points_35", "Functional_domain_points_35")),
    "sequence": ("sequence_motif_points_25", "FRE_sequence_points_25",
                 ("Sequence_motif_points_25", "Atlas_sequence_points_25")),
}
LOCUS = re.compile(r"([^:;]+):(\d+)-(\d+):([A-Za-z*]+)")
CONTEXT_STATES = {SUPPORTED, ALTERNATIVE}


def project(row, fields, aliases):
    return {field: row.get(aliases.get(field, field), row.get(field, "")) for field in fields}


def checked_locus(sequence, rule, start, end, peptide):
    bounds = coordinates(start, end, len(sequence))
    if rule and bounds and isinstance(peptide, str) and peptide and sequence[bounds[0]-1:bounds[1]] == peptide.upper():
        return rule, *bounds, peptide.upper()
    return None


def resolved_motifs(node, sequence, records, requirements, overlay):
    if node.get('Reviewed_snapshot_reuse') and node.get('Reviewed_node_evidence_json'):
        prior=json.loads(node['Reviewed_node_evidence_json'])
        verified=[]
        for site in prior.get('motif_loci',[]):
            key=checked_locus(sequence,site['rule'],site['start'],site['end'],site['peptide'])
            if not key:
                raise ValueError('Reviewed motif locus no longer matches the exact candidate FASTA: '+node['protein_id'])
            state=SUPPORTED if site.get('status')=='context_supported' else PRESCREEN
            verified.append(dict(rule=key[0],start=key[1],end=key[2],peptide=key[3],state=state,
                                 sources=[dict(source='Reviewed reconciled network locus',provenance=site)]))
        return verified
    loci = defaultdict(list)
    for token in (node.get("Observed_motif_loci") or node.get("observed_motif_loci", "")).split(";"):
        if not token.strip():
            continue
        match = LOCUS.fullmatch(token.strip())
        key = checked_locus(sequence, *match.groups()) if match else None
        if key:
            loci[key].append(dict(state=PRESCREEN, source="prior node motif locus"))
    for record in records:
        requirement = requirements.get(record["requirement_id"])
        if requirement is None or record["state"] not in CONTEXT_STATES | {PRESCREEN, CONFLICT}:
            continue
        key = checked_locus(sequence, record.get("mechanism") or requirement["signature_id"] or record["requirement_id"],
                            record.get("start"), record.get("end"), record.get("peptide"))
        if key:
            state = record["state"]
            if state in CONTEXT_STATES and requirement["assessment_state"] not in CONTEXT_STATES:
                state = PRESCREEN
            loci[key].append(dict(state=state, source=record["source"], requirement_id=record["requirement_id"]))
    for key, record in overlay:
        loci[key].append(record)

    evidence = []
    for key, sources in sorted(loci.items(), key=lambda item: (item[0][1], item[0][2], item[0][0])):
        states = {source["state"] for source in sources}
        reviewed = any(source.get("reviewed_overlay") and source["state"] == SUPPORTED for source in sources)
        status = (SUPPORTED if reviewed else MIXED if CONFLICT in states and states - {CONFLICT} else
                  CONFLICT if CONFLICT in states else SUPPORTED if states & CONTEXT_STATES else PRESCREEN)
        rule, start, end, peptide = key
        evidence.append(dict(rule=rule, start=start, end=end, peptide=peptide, state=status, sources=sources))
    return evidence


def node_points(node, detail, has_locus):
    scores, trace = {}, {}
    assessed = 0.0
    breakdown = json.loads(detail["FRE_component_breakdown"] or "{}")
    reviewed=json.loads(node.get('Reviewed_node_evidence_json') or '{}').get('score_components',{}) if node.get('Reviewed_snapshot_reuse') else {}
    for component, (field, current, historical) in POINT_FIELDS.items():
        capacity = BASE_WEIGHTS[component]
        source, value = current, detail[current]
        if field in reviewed and node.get(field) not in ('',None):
            provenance=reviewed[field]
            capacity=float(provenance['assessed_points'])
            if not 0<=capacity<=BASE_WEIGHTS[component]:
                raise ValueError('Reviewed component capacity outside configured allocation: '+node['protein_id'])
            source='Reviewed reconciled component: '+provenance['source']
            value=float(node[field])
        elif value is not None:
            capacity *= breakdown[component]["coverage"] or 0
        else:
            source = next((key for key in historical if node.get(key) not in ("", None)), "")
            value = float(node[source]) if source else None
        if component == "sequence" and value is not None and value > 0 and not has_locus:
            trace[field] = dict(source=source, withheld_value=value, reason="No FASTA-verified sequence locus")
            value = None
        if value is not None:
            if not math.isfinite(value) or not 0 <= value <= capacity + 1e-8:
                raise ValueError(f"Invalid component support on {node['protein_id']}: {field}")
            assessed += capacity
            trace[field] = dict(source=source, assessed_points=capacity)
        scores[field] = None if value is None else round(value, 4)
    available = [value for value in scores.values() if value is not None]
    return scores | dict(node_score_0_100=round(sum(available), 4) if available else None,
                         node_score_coverage_0_1=round(assessed / 100, 6)), trace


def edge_result(edge, detail, groups):
    states = {state for state, value in groups.get("PAIR", {}).values() if value is not None}
    value = detail["FRE_pair_specific_support"]
    if value is None:
        status, text = "UNASSESSED", "The sequence pair assessment is incomplete or has no configured rule."
    elif value == 0:
        status, text = (("SEQUENCE_PAIR_FEATURES_CONFLICT", "The assessed features conflict with the configured combination.")
                        if CONFLICT in states else
                        ("SEQUENCE_PAIR_FEATURES_NOT_RECOVERED", "The assessed features did not recover the configured combination."))
    elif value >= 1:
        status, text = "SEQUENCE_PAIR_FEATURES_SUPPORTED", "The configured complementary features were recovered."
    else:
        status, text = "SEQUENCE_PAIR_FEATURES_PARTIAL", "Complementary features provide partial support for the proposed mechanism."
    if edge.get("Source_url") and ("literature support" in edge.get("Interface_resolution", "").casefold()
                                  or edge.get("Edge_confidence", "").startswith("E1")):
        interface = "Source-specific literature support"
        text += " The separate source-specific literature claim is retained."
    else:
        interface = "Exact interface unresolved" if value is None else "Computational features assessed for the proposed mechanism"
    endpoint = detail["FRE_endpoint_observed_support"]
    coverage = detail["FRE_endpoint_coverage"]
    return dict(
        Interface_resolution=interface, Current_pair_evidence_state=text, pair_evidence_status=status,
        endpoint_support_score_0_100=None if endpoint is None else round(100 * endpoint, 4),
        endpoint_support_coverage_0_1=None if coverage is None else round(coverage, 6),
        pair_specific_support_score_0_100=None if value is None else round(100 * value, 4),
    )


def inventory_rows(nodes, edges):
    connected = {edge[field] for edge in edges.values() for field in ("Source_protein_id", "Target_protein_id")}
    groups = defaultdict(Counter)
    species = sorted({row["Species"] for row in nodes.values() if row["Node_type"] == "protein"})
    for protein, node in nodes.items():
        if node["Node_type"] != "protein":
            continue
        key = tuple(node[field] for field in ("Current_adhesome_tier", "Primary_functional_branch",
                                            "Network_role", "putative_audited_family", "Orthogroup"))
        groups[key][node["Species"]] += 1
        groups[key]["Connected"] += int(protein in connected)
    fields = ["Tier", "Branch", "Role", "Family", "Orthogroup", "Candidates", "Connected", "Isolated", *species]
    rows = []
    for key, counts in sorted(groups.items()):
        total = sum(counts[name] for name in species)
        rows.append(dict(zip(fields, (*key, total, counts["Connected"], total-counts["Connected"],
                                      *(counts[name] for name in species)))))
    return rows, fields


def verified_write(path, rows, fields):
    csv_out(path, rows, fields)
    for observed, expected in zip(read_rows(path), rows, strict=True):
        if observed != {key: "" if value is None else str(value) for key, value in expected.items()}:
            raise ValueError(f"Compact table failed round-trip check: {path.name}")


def publish_final(stage, nodes, edges, features, node_detail, edge_detail, feature_detail,
                  assessments, observations, sequences, pair_scores, reviewed_pairs, compact=False):
    target = stage if compact else stage / "final evidence"
    target.mkdir(exist_ok=compact)
    overlay = defaultdict(list)
    feature_rows, feature_trace = [], {}
    counts = Counter()
    for key, feature in features.items():
        combined = feature | feature_detail[key]
        cleaned = published_row(FEATURE_FILE, combined, list(combined), counts)
        row = project(cleaned, FEATURE_FIELDS, FEATURE_ALIASES)
        state = cleaned["FRE_assessment_state"]
        value = cleaned["FRE_observed_support"]
        row.update(feature_state=state, feature_support_0_1=None if state == PENDING else value)
        verified = {}
        sequence = sequences.get(row["protein_id"], "")
        detail = json.loads(cleaned["FRE_observation_sources"])
        if row["Endpoint"] != "PAIR" and row["Evo_loci"]:
            fitted = []
            for start, end, peptide, label in json.loads(row["Evo_loci"]):
                if checked_locus(sequence, row["Requirement"], start, end, peptide):
                    fitted.append([start, end, peptide, label])
                else:
                    counts["unverified_evolutionary_endpoint_loci"] += 1
                    detail.append(dict(source="Evo_loci", start=start, end=end, peptide=peptide,
                                       state=label, verification="sequence_or_coordinates_unverified"))
            row["Evo_loci"] = content(fitted)
        for hit in json.loads(row["motif_loci"] or "[]"):
            label = hit["state"]
            locus = checked_locus(sequence, row["Requirement"], hit["start"], hit["end"], hit["peptide"])
            if not locus:
                counts["unverified_exported_endpoint_motif_loci"] += 1
                detail.append(dict(source="Batch4_motif_loci", locus=hit,
                                   verification="sequence_or_coordinates_unverified"))
                continue
            verified[locus, label] = hit
        if row["Endpoint"] != "PAIR":
            for item in detail:
                if item.get("evidence_type") != "sequence_topology":
                    continue
                locus = checked_locus(sequence, row["Requirement"], item.get("start"), item.get("end"),
                                      item.get("peptide"))
                if locus and item["state"] in CONTEXT_STATES:
                    label = "context_supported_endpoint_feature"
                    verified.setdefault((locus, label), dict(start=locus[1], end=locus[2], peptide=locus[3],
                        state=label, export_records=item.get("returned_motif_refs", [])))
            for locus, label in verified:
                state = (SUPPORTED if label == "context_supported_endpoint_feature" else
                         CONFLICT if "conflict" in label else PRESCREEN)
                overlay[row["protein_id"]].append((locus, dict(state=state, source=row["Edge_ID"],
                                                              reviewed_overlay=state == SUPPORTED)))
        row["motif_loci"] = content(list(verified.values())) if verified or row["motif_loci"] else ""
        if verified:
            labels = Counter(label for _, label in verified)
            row.update(context_supported_site_count=labels["context_supported_endpoint_feature"],
                       prescreen_site_count=labels["mapped_prescreen_context_pending"],
                       conflicting_site_count=sum(n for key, n in labels.items() if "conflict" in key))
            if labels["context_supported_endpoint_feature"]:
                row["motif_requirement_state"] = "context_supported_endpoint_feature"
        elif row["motif_loci"] == "[]" and row["motif_requirement_state"] in {
                "context_supported_endpoint_feature", "mapped_prescreen_context_pending"}:
            row.update(motif_requirement_state="motif_coordinates_unverified", context_supported_site_count=0,
                       prescreen_site_count=0, conflicting_site_count=0)
        feature_rows.append(row)
        feature_trace["|".join(key)] = detail
        for item in json.loads(feature.get('Computed_observations') or '[]'):
            locus=checked_locus(sequence,row['Requirement'],item.get('start'),item.get('end'),item.get('peptide'))
            if locus and item['state'] in CONTEXT_STATES | {PRESCREEN,CONFLICT,PARTIAL}:
                overlay[row['protein_id']].append((locus,dict(state=item['state'] if item['state']!=PARTIAL else PRESCREEN,
                                                             source=item['source'])))

    sequence_requirements = defaultdict(dict)
    for row in assessments:
        if row["component"] == "sequence":
            sequence_requirements[row["protein_id"]][row["requirement_id"]] = row
    node_rows, node_trace = [], {}
    for protein, node in nodes.items():
        row = project(node, NODE_FIELDS, NODE_ALIASES)
        if node["Node_type"] == "protein":
            loci = resolved_motifs(node, sequences.get(protein, ""), observations.get(protein, ()),
                                  sequence_requirements[protein], overlay[protein])
            accepted = [site for site in loci if site["state"] in {SUPPORTED, PRESCREEN}]
            context = {(site["start"], site["end"]) for site in accepted if site["state"] == SUPPORTED}
            prescreen = {(site["start"], site["end"]) for site in accepted if site["state"] == PRESCREEN} - context
            row.update(detected_motif_rule_ids="; ".join(sorted({site["rule"] for site in accepted})),
                       observed_motif_loci="; ".join(f"{s['rule']}:{s['start']}-{s['end']}:{s['peptide']}" for s in accepted),
                       context_supported_locus_count=len(context), sequence_prescreen_locus_count=len(prescreen))
            scores, trace = node_points(node, node_detail[protein], bool(accepted))
            row.update(scores)
            counts["context_supported_intervals"] += len(context)
            counts["prescreen_intervals"] += len(prescreen)
            counts["nodes_with_sequence_score_held_for_verification"] += sum("withheld_value" in item for item in trace.values())
            node_trace[protein] = dict(components=trace, motif_loci=loci)
        node_rows.append(row)

    edge_rows, edge_trace = [], {}
    reviewed_by_edge = defaultdict(list)
    for (edge_id, _), record in reviewed_pairs.items():
        reviewed_by_edge[edge_id].append(record)
    for edge_id, edge in edges.items():
        groups = pair_scores.get(edge_id, {})
        detail = edge_detail[edge_id]
        result = edge_result(edge, detail, groups)
        edge_rows.append(project(edge, EDGE_FIELDS, {}) | result)
        counts[result["pair_evidence_status"]] += 1
        edge_trace[edge_id] = dict(endpoint_requirements=detail["FRE_endpoint_requirements"],
                                   assessed_endpoint_requirements=detail["FRE_endpoint_assessed"],
                                   reviewed_pair_evidence=reviewed_by_edge[edge_id],
                                   source_url=edge.get("Source_url", ""), pair_requirements=[
                                       dict(requirement=req, state=state, support=value)
                                       for (_, req), (state, value) in groups.get("PAIR", {}).items()])

    if compact:
        node_extra=list(dict.fromkeys(key for node in nodes.values() for key in node if key in (
            'Secondary_functional_branches','Specific_module_or_role','Classification_basis','Literature_source_URLs','Classification_replay_status','Reference_family_for_tier')
            or key.casefold().startswith(('orthology_hog','phylogeny','phylogenetic','final_annotation','architecture_','posthoc_'))))
        node_extra=[key for key in node_extra if key not in NODE_FIELDS]
        edge_extra=['Source_url','Rule_source_url','Edge_direction_meaning','Pair_evidence_scope','Rule_category','Context_gate','Expected_mechanism']
        for row in node_rows:
            row.update({key:nodes[row['protein_id']].get(key,'') for key in node_extra})
        for row in edge_rows:
            edge=edges[row['Edge_ID']]
            row.update({key:edge.get(key,'') for key in edge_extra})
        verified_write(target/'weighted_node_library.csv',node_rows,NODE_FIELDS+node_extra)
        verified_write(target/'weighted_edge_library.csv',edge_rows,EDGE_FIELDS+edge_extra)
        scoped=defaultdict(list)
        for protein,items in observations.items():
            for item in items:
                scoped[protein,item['requirement_id']].append(item)
        ledger=target/'requirement_assessment_ledger.jsonl'
        ledger_counts=Counter()
        with ledger.open('w',encoding='utf-8',newline='\n') as stream:
            def record(kind,identity,row):
                ident=hashlib.sha256(content([kind,*identity]).encode()).hexdigest()[:24]
                stream.write(content(dict(record_id=ident,record_type=kind,**row))+'\n')
                ledger_counts[kind]+=1
            for row in assessments:
                identity=(row['protein_id'],row['requirement_id'])
                record('node_requirement',identity,dict(assessment=row,observations=scoped[identity]))
            for key,trace in sorted(node_trace.items()):
                record('node_score',(key,),dict(protein_id=key,**trace))
            for key,row in zip(features,feature_rows,strict=True):
                record('pair_requirement' if row['Endpoint']=='PAIR' else 'endpoint_requirement',key,
                       dict(assessment=row,provenance=feature_trace['|'.join(key)]))
            for eid,trace in sorted(edge_trace.items()):
                record('edge_score',(eid,),dict(edge_id=eid,**trace))
        return dict(rows=dict(nodes=len(node_rows),edges=len(edge_rows),features=len(feature_rows)),counts=dict(counts),
                    ledger_records=dict(ledger_counts),files={p.name:digest(p) for p in sorted(target.iterdir()) if p.is_file()})

    inventory, inventory_fields = inventory_rows(nodes, edges)
    for filename, rows, fields in ((NODE_FILE, node_rows, NODE_FIELDS), (EDGE_FILE, edge_rows, EDGE_FIELDS),
                                   (FEATURE_FILE, feature_rows, FEATURE_FIELDS),
                                   ("compartment_family_inventory.csv", inventory, inventory_fields)):
        verified_write(target / filename, rows, fields)
    json_out(target / "audit_provenance.json", dict(nodes=node_trace, edges=edge_trace, edge_features=feature_trace))
    summary = dict(
        rows=dict(nodes=len(node_rows), edges=len(edge_rows), features=len(feature_rows), inventory=len(inventory)),
        counts=dict(counts), rules=dict(
            node_coverage="Assessed 40/35/25 component capacity divided by 100; scored historical components use their nominal capacity.",
            endpoint_support="Observed support divided by all configured endpoint rows; coverage is assessed rows divided by all endpoint rows.",
            motif_loci="Exact FASTA matches. Count distinct context-supported and prescreen intervals per protein.",
        ), files={path.name: digest(path) for path in sorted(target.iterdir())})
    json_out(target / "audit_summary.json", summary)
    return dict(directory=target.name, **summary)
