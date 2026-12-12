#!/usr/bin/env python3
"""Search complete target proteomes and compare calibrator matches with Stage 2."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import annotate_orthogroups_calibrators as rbh


ROOT = Path(__file__).resolve().parents[1]
PREPARATION = ROOT / "resource_library/orthology_phylogeny/scripts"
sys.path.insert(0, str(PREPARATION))
from prepare_reference import prepare

AUDIT_LEVEL_FIELDS = ("family_support_level", "supported_identity_level",
                      "assignment_confidence", "annotation_resolution")


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_json(path, data):
    pending = path.with_suffix(path.suffix + ".tmp")
    pending.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    pending.replace(path)


def target_files(config_path, raw, selected):
    config = load_json(config_path)
    entries = config["proteomes"]
    configured = {item["code"]: item for item in entries}
    if len(configured) != len(entries):
        raise ValueError("Target configuration contains duplicate species codes")
    codes = selected or sorted(configured)
    if not codes or len(codes) != len(set(codes)) or set(codes) - configured.keys():
        raise ValueError("Select unique species codes from the target configuration")
    targets = {}
    for code in codes:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", code) or "__" in code:
            raise ValueError(f"Invalid species code: {code}")
        entry = configured[code]
        source = (raw / entry["path"]).resolve(strict=True)
        mapping = entry.get("protein_gene_tsv")
        if mapping:
            mapping = (config_path.parent / mapping).resolve(strict=True)
        if not source.is_file() or (mapping and not mapping.is_file()):
            raise ValueError(f"{code}: expected a FASTA and, if configured, a protein-to-gene map")
        targets[code] = (source, mapping, entry.get("gene_regex"), entry.get("cdhit_executable", "cd-hit"))
    if len({v[0] for v in targets.values()}) != len(targets):
        raise ValueError("Each species must have its own source FASTA")
    return targets, config.get("qc")


def audit_rows(path, species):
    from openpyxl import load_workbook

    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = iter(book["Audited_family_assignment"].values)
        header = [str(value or "").strip() for value in next(rows)]
        columns = ("Specie", "protein_id", "grade", "putative_audited_family", "length", *AUDIT_LEVEL_FIELDS)
        offsets = {key: header.index(key) for key in columns if key in header}
        if not set(columns[:4]) <= offsets.keys():
            raise ValueError("Audit sheet requires Specie, protein_id, grade and putative_audited_family")
        result = defaultdict(dict)
        for values in rows:
            row = {key: str(values[i] or "").strip() for key, i in offsets.items()}
            code, protein = row["Specie"], row["protein_id"]
            if code not in species:
                continue
            if not protein or protein in result[code] or row["grade"] not in ("A", "B", "C", "D"):
                raise ValueError(f"Invalid or duplicate audited record: {code}/{protein}")
            if row["grade"] in ("A", "B", "C") and row["putative_audited_family"].lower() in ("", "unassigned"):
                raise ValueError(f"Grade {row['grade']} without a named audited family: {code}/{protein}")
            result[code][protein] = row
        if missing := set(species) - result.keys():
            raise ValueError("Selected targets absent from audit: " + ", ".join(sorted(missing)))
        return result
    finally:
        book.close()


def prepare_species(code, target, qc, out):
    destination = out / "prepared"
    if destination.exists():
        receipt = load_json(destination / "preparation.json")
        fasta_path = destination / f"{code}.faa"
        for filename, expected in ((fasta_path.name, receipt["output_sha256"]),
                                   ("identifier_map.tsv", receipt["sequence_qc"]["report_sha256"])):
            if rbh.digest(destination / filename) != expected:
                raise ValueError(f"{code}: prepared FASTA or identifier map changed")
        return fasta_path
    source, mapping, regex, cdhit = target
    with tempfile.TemporaryDirectory(prefix=".prepare-", dir=out) as staging:
        prepared = prepare(code, source, mapping, Path(staging) / "data", gene_regex=regex, qc=qc, cdhit=cdhit)
        prepared.parent.rename(destination)
    return destination / f"{code}.faa"


def database(key, source, folder, args):
    prefix = folder / key
    rbh.command_step(key, [args.makeblastdb, "-in", str(source), "-dbtype", "prot", "-blastdb_version",
                           "4", "-out", str(prefix)],
                     [prefix.with_suffix(f".{ext}") for ext in ("pin", "phr", "psq")], folder, args.resume)
    return prefix


def search(key, query, db, size, folder, args):
    result = folder / f"{key}.tsv"
    rbh.command_step(key, [args.blastp, "-query", str(query), "-db", str(db), "-out", str(result),
                           "-evalue", str(args.evalue), "-num_threads", str(args.threads),
                           "-max_target_seqs", str(max(5, size)), "-max_hsps", "1",
                           "-outfmt", "6 " + " ".join(rbh.FIELDS)], [result], folder, args.resume)
    return rbh.parse_hits(result)


def stage2_state(audited, sequence):
    if not audited:
        return "absent_from_audit"
    if audited.get("length") and float(audited["length"]) != len(sequence):
        return "audit_length_mismatch"
    return {"A": "supported", "B": "supported", "C": "provisional", "D": "unresolved"}[audited["grade"]]


def compare_hits(forward, reverse, labels, sequences, audit, args):
    if (forward.keys() - labels.keys() or reverse.keys() - sequences.keys() or
        any(hit["sseqid"] not in sequences for hits in forward.values() for hit in hits) or
        any(hit["sseqid"] not in labels for hits in reverse.values() for hit in hits)):
        raise ValueError("BLAST results contain identifiers outside the prepared target or calibration panel")
    directions = defaultdict(int)
    strict = {}
    statuses = []
    for query, label in labels.items():
        hits = forward.get(query, [])
        status = rbh.classify(query, hits, reverse, args)
        best = hits[0]["sseqid"] if hits else ""
        if status == "reciprocal_unique":
            strict[query] = best
        statuses.append({"calibrator_id": label["calibrator_id"], "control_role": label["control_role"],
                         "forward_best_protein_id": best, "rbh_status": status})
        for hit in hits:
            if rbh.passes(hit, args):
                directions[query, hit["sseqid"]] |= 1
    for protein, hits in reverse.items():
        for hit in hits:
            if rbh.passes(hit, args):
                directions[hit["sseqid"], protein] |= 2
    details = []
    for (query, protein), bits in sorted(directions.items()):
        audited = audit.get(protein, {})
        details.append({
            "calibrator_id": labels[query]["calibrator_id"], "control_role": labels[query]["control_role"],
            "protein_id": protein, "qualifying_forward": bool(bits & 1), "qualifying_reverse": bool(bits & 2),
            "unique_rbh": strict.get(query) == protein, "stage2_state": stage2_state(audited, sequences[protein]),
            "stage2_grade": audited.get("grade", ""), "audited_family": audited.get("putative_audited_family", ""),
            **{field: audited.get(field, "") for field in AUDIT_LEVEL_FIELDS},
        })
    return details, statuses


METHODS = {
    "unique_rbh": lambda row: row["unique_rbh"],
    "both_directions": lambda row: row["qualifying_forward"] and row["qualifying_reverse"],
    "either_direction": lambda row: True,
}
DETAIL_FIELDS = ("calibrator_id", "control_role", "protein_id", "qualifying_forward", "qualifying_reverse",
                 "unique_rbh", "stage2_state", "stage2_grade", "audited_family", *AUDIT_LEVEL_FIELDS)
STATES = ("supported", "provisional", "unresolved", "absent_from_audit", "audit_length_mismatch")
JOINED = set(STATES[:3])
LEVEL_FIELDS = ("stage2_grade", *AUDIT_LEVEL_FIELDS)


def disposition(details):
    by_method = {method: defaultdict(set) for method in METHODS}
    for row in details:
        profile = (row["stage2_state"], *(row[field] for field in LEVEL_FIELDS))
        for method, qualify in METHODS.items():
            if qualify(row):
                by_method[method][row["calibrator_id"]].add(profile)
    return by_method


def report_rows(species, outcomes, labels):
    rows = []
    levels = []
    for method, group in outcomes.items():
        for role in ("positive", "negative"):
            controls = {label["calibrator_id"] for label in labels.values() if label["control_role"] == role}
            matched_profiles = [group[key] for key in sorted(controls & group.keys())]
            matched = len(matched_profiles)
            joined = [{profile for profile in profiles if profile[0] in JOINED} for profiles in matched_profiles]
            status_counts = Counter(state for profiles in matched_profiles for state in {profile[0] for profile in profiles})
            best_grade = Counter(min({profile[1] for profile in profiles}) for profiles in joined if profiles)
            audited = sum(bool(profiles) for profiles in joined)
            names = {"supported": best_grade["A"] + best_grade["B"], "provisional": best_grade["C"],
                     "unresolved": best_grade["D"]}
            for i, field in enumerate(LEVEL_FIELDS, 1):
                values = Counter(value for profiles in joined for value in {p[i] or "not_recorded" for p in profiles})
                levels.extend({"species": species, "matching_method": method, "control_role": role,
                               "audit_dimension": field, "audit_value": value,
                               "controls_with_value": count, "controls_with_homologue": matched,
                               "percent_of_homologous_controls": round(100 * count / matched, 3)}
                              for value, count in sorted(values.items()))
            rows.append({"species": species, "matching_method": method, "control_role": role,
                         "total_controls": len(controls), "controls_with_homologue": matched,
                         "homologue_recovery_percent": round(100 * matched / len(controls), 3),
                         "controls_with_any_stage2_row": audited,
                         "stage2_row_percent_of_homologues": round(100 * audited / matched, 3) if matched else "",
                         **{f"best_stage2_grade_{grade}": best_grade[grade] for grade in "ABCD"},
                         **{f"best_stage2_{state}": count for state, count in names.items()},
                         **{f"any_stage2_{state}": status_counts[state] for state in STATES},
                         "no_joined_stage2_row": matched - audited,
                         "stage2_supported_percent_of_homologues": round(100 * names["supported"] / matched, 3) if matched else "",
                         "stage2_supported_percent_of_all_controls": round(100 * names["supported"] / len(controls), 3)})
    return rows, levels


def run(args):
    target, qc = target_files(args.targets_config, args.target_dir, args.species)
    audit = audit_rows(args.audit, target)
    calibration = rbh.fasta(args.calibrators)
    source_labels = rbh.bind_labels(calibration, rbh.table(args.labels))
    labels = {f"C{i:07d}": dict(source_labels[protein], calibrator_id=protein)
              for i, protein in enumerate(calibration, 1)}
    counts = Counter(row["control_role"] for row in labels.values())
    if set(counts) != {"positive", "negative"}:
        raise ValueError("Supply both positive and negative calibration controls")
    if args.check_inputs:
        print(json.dumps({"status": "inputs_valid", "species": list(target), "calibration_controls": counts,
                          "audit_rows": {code: len(rows) for code, rows in audit.items()}}, indent=2))
        return

    for tool in ("blastp", "makeblastdb"):
        path = shutil.which(tool)
        if path is None:
            raise ValueError(f"Install NCBI BLAST+ and put {tool} on PATH")
        setattr(args, tool, path)
    out = args.out.resolve()
    for path in (args.target_dir.resolve(), args.calibrators.resolve().parent, args.audit.resolve().parent):
        if out == path or path in out.parents:
            raise ValueError("Choose an output directory outside the input proteome, calibration and audit directories")
    input_paths = [args.targets_config, args.calibrators, args.labels, args.audit, Path(__file__),
                   Path(rbh.__file__), PREPARATION / "prepare_reference.py", PREPARATION / "pipeline.py"]
    input_paths.extend(p for source, mapping, _, _ in target.values() for p in (source, mapping) if p)
    contract = {"inputs": {str(p.resolve()): rbh.digest(p) for p in input_paths}, "species": list(target),
                "thresholds": {key: getattr(args, key) for key in
                               ("evalue", "min_identity", "min_qcov", "min_scov", "min_bit_gap", "threads")},
                "blast_versions": {tool: subprocess.check_output([getattr(args, tool), "-version"], text=True)
                                   for tool in ("blastp", "makeblastdb")}}
    receipt = out / "contract.json"
    if out.exists() and any(out.iterdir()):
        if not args.resume or not receipt.is_file() or load_json(receipt) != contract:
            raise ValueError("Existing output requires --resume with the same inputs and settings, or a fresh --out")
    else:
        out.mkdir(parents=True, exist_ok=True)
        write_json(receipt, contract)
    calibrators = out / "calibrators.faa"
    rbh.write_fasta(calibrators, ((key, calibration[row["calibrator_id"]]) for key, row in labels.items()))
    caldb = database("calibrator_db", calibrators, out, args)
    pooled = {method: defaultdict(set) for method in METHODS}
    metrics = []
    levels = []
    cohort = {}
    for code, source in target.items():
        rbh.stamp(f"SPECIES {code} START")
        folder = out / code
        folder.mkdir(exist_ok=True)
        fasta = prepare_species(code, source, qc, folder)
        sequences = rbh.fasta(fasta)
        db = database("target_db", fasta, folder, args)
        forward = search("forward", calibrators, db, len(sequences), folder, args)
        reverse = search("reverse", fasta, caldb, len(labels), folder, args)
        details, statuses = compare_hits(forward, reverse, labels, sequences, audit[code], args)
        rbh.write_table(folder / "control_homologues.tsv", DETAIL_FIELDS, details)
        rbh.write_table(folder / "rbh_status.tsv", list(statuses[0]), statuses)
        outcomes = disposition(details)
        species_metrics, species_levels = report_rows(code, outcomes, labels)
        metrics.extend(species_metrics)
        levels.extend(species_levels)
        for method, group in outcomes.items():
            for key, profiles in group.items():
                pooled[method][key].update(profiles)
        cohort[code] = {"prepared_proteome_genes": len(sequences), "stage2_audit_rows": len(audit[code]),
                        "stage2_ids_missing_from_prepared_proteome": len(audit[code].keys() - sequences.keys()),
                        "stage2_length_mismatches": sum(stage2_state(audit[code][key], sequences[key]) == "audit_length_mismatch"
                                                       for key in audit[code].keys() & sequences.keys())}
        rbh.stamp(f"SPECIES {code} COMPLETE")
    pooled_metrics, pooled_levels = report_rows("ANY_TARGET", pooled, labels)
    metrics.extend(pooled_metrics)
    levels.extend(pooled_levels)
    rbh.write_table(out / "recovery_by_species.tsv", list(metrics[0]), metrics)
    rbh.write_table(out / "stage2_levels_by_species.tsv",
                    ("species", "matching_method", "control_role", "audit_dimension", "audit_value",
                     "controls_with_value", "controls_with_homologue", "percent_of_homologous_controls"), levels)
    write_json(out / "summary.json", {"scope": "whole_gene_level_target_proteomes_after_QC", "controls": counts,
                                     "species_coverage": cohort, "recovery": metrics,
                                     "level_counting": "Each control is counted once per observed grade or level. Level totals can overlap.",
                                     "best_grade_counting": "A, B, C, D priority, among compatible audit joins only. All observed levels are also reported.",
                                     "stage2_supported_definition": "exact species and protein ID, compatible length when available, grade A or B"})
    print(f"Report: {out / 'recovery_by_species.tsv'}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("target-dir", "targets-config", "calibrators", "labels", "audit", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--species", action="append", help="Repeat to select species codes. Default: all configured targets.")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--evalue", type=float, default=1e-5)
    parser.add_argument("--min-identity", type=float, default=25)
    parser.add_argument("--min-qcov", type=float, default=50)
    parser.add_argument("--min-scov", type=float, default=50)
    parser.add_argument("--min-bit-gap", type=float, default=0)
    parser.add_argument("--check-inputs", action="store_true", help="Read-only audit and input preflight")
    parser.add_argument("--resume", action="store_true", help="Reuse verified completed BLAST and preparation checkpoints")
    args = parser.parse_args(argv)
    if (args.threads < 1 or not math.isfinite(args.evalue) or args.evalue <= 0 or
        not math.isfinite(args.min_bit_gap) or args.min_bit_gap < 0 or
        any(not 0 <= value <= 100 for value in (args.min_identity, args.min_qcov, args.min_scov))):
        parser.error("Require positive threads and E-value, nonnegative bit gap, and percentages in [0,100]")
    try:
        run(args)
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError, ImportError) as exc:
        parser.exit(1, f"ERROR: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
