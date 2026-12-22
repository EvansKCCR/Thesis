#!/usr/bin/env python3
"""Build and evaluate the Schistosoma family requirement release from saved local evidence."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile

from build_family_requirement_assessment import INPUTS, content, csv_out, emit, json_out, load
from family_requirement_assessment import (DOMAIN_SELECTORS, TOPOLOGY_MODULES, assess, tail_features,
                                           tail_reference_lookup, topology_summary)
from family_requirement_final_tables import publish_final
from family_requirement_policy import (ALTERNATIVE, APPLICABLE, CATALYTIC, CLAIM_TEXT, CONFLICT, MIXED, NA,
    PENDING, SUPPORTED, UNRESOLVED, VERSION, architecture_metadata, model, parts, valid_score)
from family_requirement_release import (EDGE_FILE, FEATURE_FILE, NODE_FILE, compare, edges_and_features,
                                        load_network, load_pair_evidence, node_metadata, overlay, sensitivity)
from family_requirement_sources import (MotifIndex, aligned_observations, catalytic_records, digest,
    domain_records, evolutionary, fasta, pfam_catalog, sequence_digest, topology)


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--network", type=Path, help="Sibling candidate_motif_network evidence, inferred from --library by default")
    p.add_argument("--out", type=Path, required=True, help="New versioned release directory")
    p.add_argument("--cache", type=Path, help="Persistent cache outside the release directory")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--overrides", type=Path, help="Reviewed requirement expressions and model selector overrides")
    p.add_argument("--alignment-anchors", type=Path, help="Reviewed full-length alignment anchor TSV")
    p.add_argument("--pair-evidence", type=Path, help="Reviewed pair-specific evidence TSV; configured complementary sequence features are assessed automatically when omitted")
    p.add_argument("--rebuild-cache", action="store_true")
    args = p.parse_args()
    if args.threads < 1:
        p.error("--threads must be at least 1")
    return args


def cohort(nodes, candidates, sequences):
    proteins = {key: row for key, row in nodes.items() if row["Node_type"] == "protein"}
    if proteins.keys() != candidates.keys():
        raise ValueError("Candidate configuration IDs differ from the protein node cohort")
    for key, node in proteins.items():
        cfg = candidates[key]
        if (cfg["family"] != node["putative_audited_family"] or cfg["orthogroup"] != node["Orthogroup"]
                or cfg["species"] != node["Species"]):
            raise ValueError(f"Audited candidate identity differs for {key}")
        if key in sequences and len(sequences[key]) != int(float(node["Length_aa"])):
            raise ValueError(f"Candidate FASTA length disagrees for {key}")
    return proteins


def assessed_per_candidate(cache, threads, version_hash, tasks, assess_one, reset):
    total = len(tasks)
    done = 0
    reused = 0
    con = sqlite3.connect(cache)
    try:
        with con:
            con.execute("CREATE TABLE IF NOT EXISTS candidates(id TEXT PRIMARY KEY, contract TEXT, assessment TEXT)")
            if reset:
                con.execute("DELETE FROM candidates")
        with ThreadPoolExecutor(max_workers=threads) as pool:
            for offset in range(0, total, 64):
                pending, results = [], {}
                for protein, key, argument in tasks[offset:offset+64]:
                    contract = hashlib.sha256((version_hash + key).encode("utf-8")).hexdigest()
                    found = con.execute("SELECT assessment FROM candidates WHERE id=? AND contract=?",
                                        (protein, contract)).fetchone()
                    if found:
                        results[protein] = json.loads(found[0])
                        reused += 1
                    else:
                        pending.append((protein, contract, argument))
                with con:
                    for (protein, contract, _), result in zip(pending, pool.map(assess_one, (x[2] for x in pending))):
                        serialized = content(result)
                        con.execute("INSERT OR REPLACE INTO candidates VALUES(?,?,?)",
                                    (protein, contract, serialized))
                        results[protein] = json.loads(serialized)
                for protein, _, _ in tasks[offset:offset+64]:
                    yield protein, results[protein]
                done += len(results)
                if done == total or (done // 256 != (done-len(results)) // 256):
                    print(f"Candidate requirements {done}/{total} ({reused} reused)", flush=True)
    finally:
        con.close()


def statuses(out, assessment, observations, detector_rows):
    csv_out(out / "candidate_requirement_assessments.csv", assessment)
    csv_out(out / "family_requirement_observations.csv", observations,
            ["observation_id", "protein_id", "requirement_id", "state", "source", "evidence_json"])
    for filename, predicate in {
        "architecture_assessment": lambda r: r["component"] == "architecture",
        "functional_domain_assessment": lambda r: r["component"] == "functional_domain",
        "sequence_signature_assessment": lambda r: r["component"] == "sequence",
        "unresolved_requirement_ledger": lambda r: r["assessment_state"] in {PENDING, UNRESOLVED},
        "mixed_evidence_ledger": lambda r: r["assessment_state"] in {MIXED, CONFLICT},
    }.items():
        csv_out(out / f"{filename}.csv", (r for r in assessment if predicate(r)), list(assessment[0]))
    csv_out(out / "evolutionary_alternative_assessment.csv", (r for r in observations
            if json.loads(r["evidence_json"]).get("alternative_type") or r["state"] == ALTERNATIVE),
            ["observation_id", "protein_id", "requirement_id", "state", "source", "evidence_json"])
    csv_out(out / "detector_mapping_audit.csv", detector_rows)


def detector_audit(rules, pfam, cdd):
    output = []
    for key, rule in rules.items():
        if rule.kind != "expected_module":
            continue
        p = sorted(set(rule.pfam) & pfam)
        c = {sel: sorted(cdd[sel]) for sel in rule.cdd if sel in cdd}
        topo = model(rule.feature) in TOPOLOGY_MODULES
        output.append(dict(requirement_id=key, family_id=rule.family_id, expected_feature=rule.feature,
                           pfam_accessions=";".join(p), cdd_saved_model_matches=content(c),
                           absent_pfam_selectors=";".join(sorted(set(rule.pfam)-pfam)),
                           absent_cdd_selectors=";".join(sorted(set(rule.cdd)-cdd.keys())),
                           detector_resolution=("COMPONENT_SPECIFIC_MODEL" if p else
                             "LOCAL_MODEL_ALIAS_PRESENT" if c else "TOPOLOGY_SUPPORTED_COMPONENT" if topo else
                             "DETECTOR_MAPPING_PENDING"),
                           interpretation="Exact local catalogue or saved hit aliases; definition and applicability are separate"))
    return output


def ancestral_ledger(out, candidates, existing, legacy_states, anchors, assessment, crosswalk):
    inverse = defaultdict(set)
    for row in crosswalk:
        if row["relation"] in {"EQUIVALENT_ENDPOINT_FEATURE", "COMPONENT_OF_SIGNATURE"}:
            inverse[row["previous_rule_id"]].add(row["canonical_requirement_id"])
    by_requirement = {(r["protein_id"], r["requirement_id"]) for r in assessment}
    def rows():
        for protein, candidate in candidates.items():
            for rule in sorted(set(parts(candidate["existing_candidate_rule_ids"]))):
                found = existing.get((protein, rule), []) + anchors.get((protein, rule), [])
                original = sorted(legacy_states.get((protein, rule), ()))
                yield dict(protein_id=protein, rule_id=rule, evidence_state="OBSERVATIONS_RETAINED" if found else
                           "PRIOR_ASSESSMENT_CARRIED_FORWARD" if any(s != "NOT_EVALUATED" for s in original) else "NOT_ASSESSED",
                    legacy_evaluation_states=content(original),
                    source_observation_count=len(found), sources=content(sorted({x["source"] for x in found})),
                    linked_requirement_ids=content(sorted(r for r in inverse[rule] if (protein, r) in by_requirement)),
                    policy_version=VERSION)
    csv_out(out / "node_feature_rule_ledger.csv", rows())


def summarize(out, nodes, edges, features, data, assessment, evidence, node_detail, edge_detail, detector,
              scores, prepared, errors, motif_counts, crosswalk):
    states = Counter(r["assessment_state"] for r in assessment)
    applicable = Counter(r["requirement_applicability"] for r in assessment)
    eval_count = sum(r["observed_support_score"] is not None for r in assessment)
    def old_float(row, key):
        return float(row[key]) if row.get(key) else None
    def coverage_dist(values):
        return Counter("unavailable" if v is None else "0" if v == 0 else "1" if v == 1 else
                       "(0,0.25)" if v < .25 else "[0.25,0.50)" if v < .5 else
                       "[0.50,0.75)" if v < .75 else "[0.75,1)" for v in values)
    summary = dict(
        family_categories=len(data["families"]), mapped_candidates=len(data["candidates"]),
        candidate_requirements_configured=len(assessment), candidate_requirements_scored=eval_count,
        distinct_legacy_rules_reused=len({r["previous_rule_id"] for r in crosswalk if r["relation"] in
                                        {"EQUIVALENT_ENDPOINT_FEATURE", "COMPONENT_OF_SIGNATURE"}}),
        semantically_duplicate_requirements=sum(r["relation"] == "IDENTICAL_CONFIGURATION" for r in crosswalk),
        expected_modules_assessed=sum(r["requirement_type"]=="expected_module" and r["observed_support_score"] is not None for r in assessment),
        detector_mappings_pending=sum(r["detector_resolution"]=="DETECTOR_MAPPING_PENDING" for r in detector),
        resolved_local_detector_rows=sum(r["detector_resolution"]!="DETECTOR_MAPPING_PENDING" for r in detector),
        alternative_architectures_assessed=len({r["protein_id"] for r in assessment if r["observed_support_score"] is not None
            and architecture_metadata(nodes[r["protein_id"]]["putative_audited_family"])}),
        topology_assessments=sum(x.get("resolution")=="TOPOLOGY_SUPPORTED_COMPONENT" for x in evidence),
        context_supported_loci=len({(x["protein_id"],x.get("start"),x.get("end")) for x in evidence if x["state"] in {SUPPORTED, ALTERNATIVE}}),
        canonical_motif_observations=sum(x.get("peptide")=="GFFKR" and x["state"]==SUPPORTED for x in evidence),
        evolutionary_alternative_observations=sum(bool(x.get("alternative_type")) or x["state"]==ALTERNATIVE for x in evidence),
        catalytic_signature_requests_scored=sum(r["signature_id"] in CATALYTIC and r["observed_support_score"] is not None for r in assessment),
        legacy_component_scores_revised=0, new_population_is_versioned_overlay=True,
        new_node_fields_with_values=sum(v is not None and v != "" for row in node_detail.values() for v in row.values()),
        state_counts=states, applicability_counts=applicable, protein_nodes=sum(r["Node_type"]=="protein" for r in nodes.values()),
        nonprotein_nodes=sum(r["Node_type"]!="protein" for r in nodes.values()), proposed_edges=len(edges), edge_features=len(features),
        legacy_scored_nodes=sum(bool(n.get("Atlas_node_score_0_100")) for n in nodes.values()),
        legacy_scored_edges=sum(bool(r.get("Atlas_edge_score_0_100")) for r in edges.values()),
        scored_nodes=sum(row["FRE_family_specific_normalized_score"] is not None for row in node_detail.values()),
        scored_endpoint_sets=sum(row["FRE_endpoint_normalized_support"] is not None for row in edge_detail.values()),
        scored_exact_pair_sets=sum(row["FRE_pair_specific_support"] is not None for row in edge_detail.values()),
        node_coverage_distribution=coverage_dist(r["FRE_family_specific_assessment_coverage"] for r in node_detail.values()),
        endpoint_coverage_distribution=coverage_dist(r["FRE_endpoint_coverage"] for r in edge_detail.values()),
        experiment_availability_blocked_candidates=0, experiment_availability_blocked_edges=0,
        malformed_or_unmatched_observations=errors, motif_index=motif_counts,
    )
    json_out(out / "assessment_summary.json", summary)
    json_out(out / "scoring_summary.json", dict(
        sensitivity=sensitivity(prepared, scores),
        legacy_to_versioned_node_normalized=compare(
            {k: old_float(row, "Completion_normalized_support_0_100") for k, row in nodes.items()},
            {k: n["FRE_family_specific_normalized_score"] for k,n in node_detail.items()}),
        legacy_to_versioned_node_observed=compare(
            {k: old_float(row, "Atlas_node_observed_support_0_100") for k,row in nodes.items()},
            {k:n["FRE_family_specific_observed_support"] for k,n in node_detail.items()}),
        legacy_edge_comparison="Legacy network scores and versioned endpoint support have different denominators.",
        score_semantics=CLAIM_TEXT,
    ))
    json_out(out / "validation_summary.json", dict(status="PASS", checks=[
        "Unique and valid candidate, node, requirement, edge, and feature keys",
        "Protein-specific requirements excluded from nonprotein nodes",
        "All original rows and retained evidence fields verified after CSV round trip",
        "Cleaned table schemas retain scores, unresolved evidence and graph identifiers",
        "Requirement and feature scores bounded; non-applicable and unknown requirements are null",
        "No experiment-availability gate for a candidate or edge",
        "Pair-specific data keyed by exact endpoints, edge, template and requirement",
    ], synthetic_test_status="Run the separately supplied unit test command"))
    report = f"""# Family requirement evaluation v1.1

{CLAIM_TEXT}

The release mapped {summary['mapped_candidates']:,} candidates in {summary['family_categories']:,} family categories.
It assessed {eval_count:,} of {len(assessment):,} candidate requirements with a numeric computational support value.
There are {applicable[NA]:,} non-applicable and {applicable[UNRESOLVED]:,} applicability-unresolved requirements.
The requirement assessment table retains {states[MIXED]:,} mixed and {states[CONFLICT]:,} conflicting requirements.
The detector audit lists {summary['detector_mappings_pending']:,} expected modules with mapping pending.
The release carries forward {len(edges):,} proposed edges, with versioned endpoint support on
{summary['scored_endpoint_sets']:,} and exact pair requirements assessed on {summary['scored_exact_pair_sets']:,}.
The proposed-edge CSV retains the inherited pair claims alongside the v1.1 assessment.
The published network tables retain prior reference scores alongside versioned support.
The output manifest identifies omitted fields and records the cleared warning tags.

See assessment_summary.json for evidence recovery and coverage. See scoring_summary.json for sensitivity calculations.
The current v1.1 workflow uses local saved evidence. Unresolved rows retain the reason and source provenance.
"""
    (out / "reconciliation_report.md").write_text(report, encoding="utf-8")


def evaluate(args):
    library = args.library.resolve()
    network = (args.network or library.parent / "motif_annotation_scan" / "candidate_motif_network").resolve()
    out = args.out.resolve()
    cache = (args.cache or library / ".family_requirement_cache_v1_1").resolve()
    if out.exists() or cache == out or out in cache.parents:
        raise ValueError("Choose a new output directory and a separate persistent cache")
    cache.mkdir(parents=True, exist_ok=True)
    compiled = getattr(args,'compiled',None) or load(library, args.overrides)
    data, _, candidates, _, rules, targets, crosswalk, _ = compiled
    nodes, edges, features = getattr(args,'network_data',None) or load_network(library)
    snapshot_matches=getattr(args,'snapshot_matches',False)
    if getattr(args,'prior_reviewed',False):
        for node in nodes.values():
            if snapshot_matches and node.get('Reviewed_node_evidence_json'):
                node['Reviewed_snapshot_reuse']=True
        if not snapshot_matches:
            for fid,row in list(features.items()):
                if row.get('evidence_reuse')=='exact reviewed endpoints and sequence hashes':
                    features[fid]={key:row[key] for key in ('Edge_ID','Template_ID','Endpoint','protein_id','Requirement')}
                    features[fid].update(feature_state='assessment_pending',evidence_reuse='current assessment required',
                        Superseded_prior_evidence=content(row))
    saved = network / "candidate_motif_evidence"
    paths = {
        "fasta": library / "Motif_context" / "candidates.faa",
        "evolutionary": library / "Motif_context" / "evolutionary_observations.json",
        "topology": network / "annotation_motifs_context/context/deeptmhmm_predicted_topologies.3line",
        "cdd": saved / "domain_evidence.tsv",
        "catalysis": saved / "domain_catalytic_assessment.tsv",
        "policy": network / "policy.json",
    }
    paths.update(getattr(args,'evidence_paths',{}))
    compact = getattr(args,'compact',False)
    print("Checking source coordinates and identifier contracts", flush=True)
    seq = fasta(paths["fasta"])
    proteins = cohort(nodes, candidates, seq)
    seq = {key: value for key, value in seq.items() if key in proteins}
    evidence_fasta=getattr(args,'evidence_fasta',None)
    if evidence_fasta:
        original=fasta(evidence_fasta)
        evidence_seq={key:value for key,value in seq.items() if original.get(key)==value}
    else:
        evidence_seq=seq if not compact else {}
    topologies, problems = topology(paths["topology"], seq)
    settings_path = paths["policy"]
    registry=getattr(args,'registry',None)
    settings = (registry['motif_policy'] if registry else json.loads(settings_path.read_text(encoding="utf-8-sig")))["deterministic_evolutionary_scoring"]
    pfam_path = getattr(args,'pfam_catalog',None) or library.parent / "integrin_adhesome_analysis/resource_library/detection/databases/pfam/source_v1.0"
    catalogue = pfam_catalog(pfam_path)
    selectors = set().union(*(set(r.pfam+r.cdd) for r in rules.values())) | DOMAIN_SELECTORS
    atlas_hits={feature['protein_id']:[] for feature in features.values() if feature.get('evidence_reuse')=='current assessment required' and feature['Endpoint']!='PAIR'} if registry else None
    domains, aliases, domain_issues = domain_records(proteins, seq, paths["cdd"], catalogue, selectors,
                                                        evidence_sequences=evidence_seq,atlas_hits=atlas_hits)
    problems.update(domain_issues)
    existing_pairs = {(p, rid) for p, candidate in candidates.items()
                      for rid in parts(candidate["existing_candidate_rule_ids"])}
    previous_rules = {rule for _, rule in existing_pairs}
    legacy, legacy_states, evo_issues = evolutionary(paths["evolutionary"], evidence_seq, previous_rules)
    problems.update(evo_issues)
    catalysis = catalytic_records(paths["catalysis"], evidence_seq, previous_rules, existing_pairs)
    if registry:
        from atlas_requirements import assess_endpoints
        n_endpoint=assess_endpoints(features,proteins,seq,topologies,atlas_hits,legacy,catalysis,registry)
        print(f'Evaluated {n_endpoint} distinct current endpoint rule targets; prior exact observations reused',flush=True)
    anchored, alignment_hashes = aligned_observations(args.alignment_anchors, seq, candidates, existing_pairs)
    pair_evidence = load_pair_evidence(args.pair_evidence, edges, features)
    motif_index = MotifIndex(cache / "motif_index.sqlite", seq, args.rebuild_cache)
    try:
        sequence_contract = hashlib.sha256(content({p: sequence_digest(s) for p,s in seq.items()}).encode()).hexdigest()
        motif_counts, motif_hashes = motif_index.index(getattr(args,'motif_dir',None) or library / "Motif_context/adhesion_motif_annotations_by_family",
                                                       VERSION + sequence_contract)
        refs = tail_reference_lookup(motif_index, proteins, seq, topologies)
    finally:
        motif_index.close()
    tails = {p: tail_features(n, p, seq.get(p,""), topologies.get(p), refs, settings) for p,n in proteins.items()}

    primary = {row["requirement_id"]: row["canonical_requirement_id"] for row in crosswalk if not row["previous_rule_id"]}
    assigned = defaultdict(dict)
    for (protein, raw_id), target in targets.items():
        req = primary[raw_id]
        assigned[protein].setdefault(req, target)
    code = Path(__file__).resolve().parent
    script_names = ("evaluate_family_requirements.py", "family_requirement_sources.py", "family_requirement_policy.py",
                    "family_requirement_assessment.py", "family_requirement_release.py",
                    "family_requirement_projection.py", "build_family_requirement_assessment.py",
                    "family_requirement_final_tables.py")
    if registry:
        script_names += ('atlas_requirements.py','atlas_context.py','atlas_feature_evaluation.py','atlas_domain_evidence.py','network_reconstruction.py')
    code_hashes = {name: digest(code / name) for name in script_names}
    tasks = []
    for p, n in sorted(proteins.items()):
        rows = sorted(assigned[p].items())
        inherited = sorted(parts(candidates[p]["existing_candidate_rule_ids"]))
        fingerprint = content(dict(node={k:n.get(k,'') for k in ('protein_id','putative_audited_family','Node_type','Network_role','Orthogroup')}, targets=rows, rule_settings={rid: vars(rules[rid]) for rid,_ in rows},
            seq_hash=sequence_digest(seq.get(p,"")), domains=domains[p], topo=topologies.get(p), tails=tails[p],
            preexisting={rid: [legacy.get((p,rid), []), catalysis.get((p,rid), []), anchored.get((p,rid), [])] for rid in inherited}))
        tasks.append((p, hashlib.sha256(fingerprint.encode()).hexdigest(), (p,n,rows)))

    def assess_one(task):
        p, n, rows = task
        return [assess(rules[rid], n, target, domains[p], seq.get(p,""), topologies.get(p), tails[p],
                       legacy, catalysis, anchored) for rid,target in rows]

    assessments, observations, evidence = [], [], []
    node_obs = defaultdict(list)
    for protein, items in assessed_per_candidate(cache / "assessment.sqlite", args.threads, content(code_hashes),
                                                  tasks, assess_one, args.rebuild_cache):
        for row, records in items:
            if not valid_score(row["observed_support_score"]) or (
                row["requirement_applicability"] != APPLICABLE and row["observed_support_score"] is not None
            ):
                raise ValueError(f"Invalid assessment value for {protein} {row['requirement_id']}")
            assessments.append(row)
            records = sorted({content(r): r for r in records}.values(), key=content)
            for record in records:
                payload = dict(protein_id=protein, requirement_id=row["requirement_id"], **record)
                node_obs[protein].append(payload)
                if not compact:
                    evidence.append(payload)
                    identity = hashlib.sha256(content(payload).encode("utf-8")).hexdigest()[:24]
                    observations.append(dict(observation_id=identity, protein_id=protein, requirement_id=row["requirement_id"],
                                             state=record["state"], source=record["source"], evidence_json=content(record)))

    node_detail, prepared = node_metadata(nodes, assessments, candidates, node_obs)
    feature_detail, edge_detail, scores = edges_and_features(edges, features, assessments, crosswalk, tails, pair_evidence)
    for row in feature_detail.values():
        if not valid_score(row["FRE_observed_support"]):
            raise ValueError("Invalid feature score")
    detector = detector_audit(rules, catalogue, aliases)
    out.parent.mkdir(parents=True, exist_ok=True)
    print("Writing and checking the versioned release", flush=True)
    with tempfile.TemporaryDirectory(prefix=".family-requirements-", dir=out.parent) as scratch:
        stage = Path(scratch) / "release"
        stage.mkdir()
        if compact:
            final_tables=publish_final(stage,nodes,edges,features,node_detail,edge_detail,feature_detail,
                assessments,node_obs,seq,scores,pair_evidence,compact=True)
            json_out(stage/'assessment_metadata.json',dict(version=VERSION,status='complete',**final_tables,
                requirements=len(assessments),scored_requirements=sum(r['observed_support_score'] is not None for r in assessments),
                state_counts=dict(Counter(r['assessment_state'] for r in assessments)),
                applicability_counts=dict(Counter(r['requirement_applicability'] for r in assessments)),
                detector_mappings_pending=sum(r['detector_resolution']=='DETECTOR_MAPPING_PENDING' for r in detector),
                missing_sequence_count=len(proteins)-len(seq),sequence_matched_saved_evidence=len(evidence_seq),
                reviewed_snapshot_reused=snapshot_matches,reviewed_node_scores_reused=sum(bool(n.get('Reviewed_snapshot_reuse')) for n in proteins.values()),
                topology_verified=len(topologies),source_issues=dict(problems),motif_index=motif_counts,
                scoring_sensitivity=sensitivity(prepared,scores),claim=CLAIM_TEXT,
                inputs={key:dict(path=str(p),sha256=digest(p) if p.is_file() else None) for key,p in paths.items()},
                code=code_hashes,source_motif_sha256=motif_hashes))
            stage.rename(out)
            print(f'Completed integrated evidence weighting at {out}',flush=True)
            return
        emit(stage, compiled)
        statuses(stage, assessments, observations, detector)
        ancestral_ledger(stage, candidates, legacy, legacy_states, anchored, assessments, crosswalk)
        table_cleanup = {
            "scope": "Published node, proposed edge, and edge feature CSVs",
            "source_evidence": "See input_manifest.json for the original evidence tables.",
            "tables": {
                NODE_FILE: overlay(stage, nodes, node_detail, NODE_FILE, "node_field_change_log.csv"),
                EDGE_FILE: overlay(stage, edges, edge_detail, EDGE_FILE, "edge_field_change_log.csv"),
                FEATURE_FILE: overlay(stage, features, feature_detail, FEATURE_FILE, "feature_field_change_log.csv"),
            },
        }
        final_tables = publish_final(stage, nodes, edges, features, node_detail, edge_detail, feature_detail,
                                     assessments, node_obs, seq, scores, pair_evidence)
        csv_out(stage / "topology_context_assessment.csv", (
            dict(protein_id=p, topology_verification="SEQUENCE_VERIFIED" if p in topologies else "NOT_ASSESSED",
                 topology_context=content(topology_summary(topologies.get(p))),
                 deeploc=n.get("Batch3_DeepLoc_Localizations") or n.get("DeepLoc"),
                 signalp=n.get("Batch3_SignalP_prediction") or n.get("SignalP"),
                 predicted_topology_summary=n.get("Batch3_DeepTMHMM_summary") or n.get("DeepTMHMM"))
            for p,n in proteins.items()))
        summarize(stage, nodes, edges, features, data, assessments, evidence, node_detail, edge_detail, detector,
                  scores, prepared, problems, motif_counts, crosswalk)
        for key, name in INPUTS.items():
            paths["config_" + key] = library / name
        for name in (NODE_FILE, EDGE_FILE, FEATURE_FILE, "family_expected_module_library.json"):
            paths[name] = library / name
        for name, path in (("overrides", args.overrides), ("alignment_anchors", args.alignment_anchors),
                           ("pair_evidence", args.pair_evidence)):
            if path:
                paths[name] = path
        manifest = {key: dict(path=str(p.resolve()), sha256=digest(p) if p.is_file() else None)
                    for key,p in paths.items()}
        json_out(stage / "input_manifest.json", dict(version=VERSION, files=manifest, motif_files=motif_hashes,
            alignments=alignment_hashes, policy=settings, code=code_hashes, verified_pfam_accessions=sorted(catalogue),
            pfam_catalogue_path=str(pfam_path)))
        (stage / "README.md").write_text(
            "# Family requirement evaluation v1.1\n\n"
            "The three network CSVs retain stable identifiers, prior reference scores and versioned FRE_ evidence. "
            "The output manifest lists omitted fields and records resolved warning cleanup. "
            "Assessment coverage and support use separate denominators.\n"
            "The compact network tables and their audit provenance are in final evidence/.\n"
            "The input manifest identifies the authoritative source files. See reconciliation_report.md and both summary JSON files.\n",
            encoding="utf-8")
        (stage / "CHANGELOG.md").write_text(
            "# v1.1\n\nAdded requirement-level evidence, coverage, separately scoped edge support and sensitivity summaries.\n"
            "The node, edge feature and proposed edge tables use the reviewed release schemas.\n",
            encoding="utf-8")
        json_out(stage / "output_manifest.json", dict(version=VERSION, table_cleanup=table_cleanup,
            final_evidence=final_tables, files={p.relative_to(stage).as_posix(): digest(p)
                                              for p in sorted(stage.rglob("*")) if p.is_file()}))
        if out.exists():
            raise FileExistsError(f"Output directory appeared during evaluation: {out}")
        stage.rename(out)
    print(f"Completed {VERSION} release at {out}", flush=True)


if __name__ == "__main__":
    evaluate(cli())

