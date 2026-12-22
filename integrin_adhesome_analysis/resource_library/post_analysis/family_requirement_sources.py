"""Readers and resumable index for saved sequence, domain, topology and motif evidence."""

from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import sys

from family_requirement_policy import (ALTERNATIVE, CONFLICT, OBSERVED, PARTIAL, PRESCREEN,
                                      SUPPORTED, model)


# Saved assessment tables can contain large JSON fields. Use the platform's
# supported CSV limit for both the streamed evidence tables and the motif index.
try:
    csv.field_size_limit(sys.maxsize)
except OverflowError:
    csv.field_size_limit(2_147_483_647)


def read_rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        try:
            if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
                raise ValueError(f"Missing or duplicate field names in {path}")
            for row in reader:
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"Malformed table row in {path}:{reader.line_num}")
                yield row
        except csv.Error as exc:
            raise ValueError(f"Cannot parse {path} after line {reader.line_num}: {exc}") from exc


def keyed(rows, *keys, allow_empty=()):
    result = {}
    for row in rows:
        values = tuple(row[k] for k in keys)
        key = values[0] if len(values) == 1 else values
        if any(not v and field not in allow_empty for field, v in zip(keys, values)) or key in result:
            raise ValueError(f"Empty or duplicate key {keys}: {key}")
        result[key] = row
    return result


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fasta(path):
    result = {}
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in result:
                    raise ValueError(f"Duplicate FASTA ID {key} in {path}")
                result[key] = []
            elif line.strip():
                result[key].append(line.strip().upper())
    return {k: "".join(parts) for k, parts in result.items()}


def sequence_digest(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def coordinates(start, end, length):
    try:
        a, b = int(start), int(end)
    except (TypeError, ValueError):
        return None
    return (a, b) if 1 <= a <= b <= length else None


def topology(path, sequences):
    observations = {}
    issues = Counter()
    if not path.is_file():
        return observations, issues
    seen = {}
    with path.open(encoding="utf-8-sig") as stream:
        lines = (line.strip() for line in stream if line.strip())
        for header in lines:
            seq, states = next(lines, ""), next(lines, "")
            if not header.startswith(">") or not states:
                raise ValueError(f"Malformed DeepTMHMM three-line record: {header}")
            protein = header[1:].split()[0]
            if protein not in sequences:
                continue
            if protein in seen:
                if seen[protein] != (seq, states):
                    issues["conflicting_topology_records"] += 1
                    observations.pop(protein, None)
                continue
            seen[protein] = seq, states
            if seq != sequences[protein] or len(states) != len(seq) or set(states) - set("IOMBS"):
                issues["invalid_or_unmatched_topology"] += 1
                continue
            observations[protein] = states
    return observations, issues


def pfam_catalog(directory):
    accessions = set()
    for path in sorted(directory.glob("PF*.hmm")):
        with path.open(encoding="ascii") as stream:
            for line in stream:
                if line.startswith("ACC "):
                    accessions.add(model(line.split()[1]))
                    break
                if line.startswith("HMM "):
                    break
    return accessions


def domain_records(nodes, sequences, cdd_path, pfam_registry, wanted, *, evidence_sequences=None, atlas_hits=None):
    records = defaultdict(list)
    aliases = defaultdict(set)
    issues = Counter()
    for protein, row in nodes.items():
        for match in re.finditer(r"(PF\d{5}(?:\.\d+)?):(\d+)-(\d+)", row["Pfam_architecture"]):
            accession = model(match[1])
            if accession not in wanted:
                continue
            position = coordinates(match[2], match[3], len(sequences.get(protein, "")))
            if not position:
                issues["invalid_pfam_coordinates"] += 1
                continue
            records[protein].append(dict(model=accession, aliases=[accession], start=position[0], end=position[1],
                                         source=f"schistosoma_adhesome_node_evidence.csv:{protein}:Pfam_architecture",
                                         evidence_type="Pfam", resolution="COMPONENT_SPECIFIC_MODEL" if accession in pfam_registry
                                         else "DETECTOR_MAPPING_PENDING", model_coverage=None, query_coverage=None,
                                         incomplete=None, state=OBSERVED if accession in pfam_registry else PARTIAL))
    if not cdd_path.is_file():
        return records, aliases, issues
    evidence_sequences = sequences if evidence_sequences is None else evidence_sequences
    seen = set()
    for line, row in enumerate(read_rows(cdd_path, "\t"), 2):
        accession = model(row["accession"])
        hit_name = row.get('name') or row.get('short_name','')
        name = model(hit_name)
        names = {accession, name}
        if row["hit_type"] == "superfamily":
            names.add(name.removesuffix(" superfamily"))
        matching = names & wanted
        protein = row.get('protein_id') or row.get('sequence_id','')
        retain_atlas = atlas_hits is not None and protein in atlas_hits
        if not matching and not retain_atlas:
            continue
        for alias in matching:
            aliases[alias].add((accession, row["hit_type"]))
        if protein not in nodes:
            continue
        if protein not in evidence_sequences or row.get('sequence_verified','true').casefold() not in {"true", "1"}:
            issues["unverified_cdd_protein"] += 1
            continue
        position = coordinates(row["start"], row["end"], len(sequences.get(protein, "")))
        if not position:
            issues["invalid_cdd_coordinates"] += 1
            continue
        try:
            evalue = float(row["evalue"])
            bits = float(row["bitscore"])
        except ValueError:
            issues["invalid_cdd_score"] += 1
            continue
        if not 0 <= evalue <= 1e-5 or not 0 <= bits < float("inf"):
            continue
        identity=(protein,accession,name,*position,row['hit_type'],evalue,bits,row['incomplete'])
        if identity in seen:
            continue
        seen.add(identity)
        if retain_atlas:
            atlas_hits[protein].append(dict(accession=row['accession'],name=hit_name,start=position[0],end=position[1],
                evalue=evalue,bitscore=bits,hit_type=row['hit_type'],sequence_verified=True,incomplete=row['incomplete']))
        if not matching:
            continue
        incomplete = row["incomplete"] not in {"", "-", "none"}
        # Specific CDD means model-specific. Module equivalence is still a curator decision.
        resolution = ("SUPERFAMILY_MODEL" if row["hit_type"] == "superfamily" else
                      "COMPONENT_SPECIFIC_MODEL" if row["hit_type"] == "specific" and not incomplete else
                      "REGIONAL_SEQUENCE_SUPPORT")
        records[protein].append(dict(model=accession, aliases=sorted(matching), start=position[0], end=position[1],
                                     source=f"{cdd_path.name}:{line}:{row.get('source','')}:{row.get('source_line','')}",
                                     evidence_type="CDD", resolution=resolution, model_coverage=None,
                                     query_coverage=(position[1] - position[0] + 1) / len(sequences[protein]),
                                     evalue=evalue, bitscore=bits, incomplete=incomplete,
                                     state=OBSERVED if resolution == "COMPONENT_SPECIFIC_MODEL" else PARTIAL))
    return records, aliases, issues


def evolutionary(path, sequences, requirements):
    observations = defaultdict(list)
    states = defaultdict(set)
    issues = Counter()
    if not path.is_file():
        return observations, states, issues
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    if isinstance(data, dict):
        data = data["observations"]
    for index, row in enumerate(data):
        protein = row["protein_id"]
        rule = row["parent_rule_id"]
        if protein not in sequences or rule not in requirements:
            continue
        states[protein, rule].add(row["evaluation_status"])
        seq = sequences[protein]
        saved_sha = row.get("provenance", {}).get("sequence_sha256")
        if saved_sha and saved_sha != sequence_digest(seq):
            issues["evolutionary_sequence_digest_mismatch"] += 1
            continue
        for hit in row.get("regex_hits", []):
            pos = coordinates(hit["start"], hit["end"], len(seq))
            if not pos or seq[pos[0]-1:pos[1]] != hit["residues"]:
                issues["invalid_evolutionary_coordinates_or_peptide"] += 1
                continue
            a, b = pos
            check = hit.get("context_checks", {})
            decision = hit["decision"]
            alternative = bool(hit.get("alternative_site"))
            fully_contextual = all(check.get(gate) == "pass" for gate in ("family_role", "region", "family_architecture"))
            # The old eligibility bit is provenance. Verified context controls the new state.
            state = (CONFLICT if decision == CONFLICT or "fail" in check.values() else
                     ALTERNATIVE if fully_contextual and alternative else
                     SUPPORTED if fully_contextual else PRESCREEN)
            observations[protein, rule].append(dict(
                state=state, start=a, end=b, peptide=hit["residues"], variant_id=hit.get("variant_id"),
                source=f"{path.name}#{index}/regex_hits", mechanism=rule,
                resolution="REGIONAL_SEQUENCE_SUPPORT", check_provenance=check, saved_state=decision,
                legacy_network_eligible=hit.get("network_eligible"),
                alignment_status=row.get("motif_conservation_status"),
                alternative_type="degenerate_or_evolutionary_variant" if alternative else "saved_motif_variant",
            ))
        for rescue in row.get("alignment_rescue_proposals", []):
            # An unverified coordinate or a proposal stays in provenance and earns no credit.
            a, b = rescue.get("start", rescue.get("start_aa")), rescue.get("end", rescue.get("end_aa"))
            peptide = rescue.get("residues") or rescue.get("matched_sequence")
            if not coordinates(a, b, len(seq)) or not peptide or seq[int(a)-1:int(b)] != peptide:
                issues["unusable_alignment_rescue_coordinates"] += 1
                continue
            observations[protein, rule].append(dict(state=PRESCREEN, start=int(a), end=int(b), peptide=peptide,
                source=f"{path.name}#{index}/alignment_rescue_proposals", mechanism=rule,
                resolution="ALIGNMENT_SUPPORTED_COMPONENT", alternative_type="alignment_anchored_proposal",
                saved_state=row.get("evaluation_status"), legacy_network_eligible=row.get("network_eligible")))
    return observations, states, issues


def catalytic_records(path, sequences, requirements, expected):
    results = defaultdict(list)
    if not path.is_file():
        return results
    for line, row in enumerate(read_rows(path, "\t"), 2):
        protein, rule = row["protein_id"], row["rule_id"]
        if (protein, rule) not in expected or rule not in requirements:
            continue
        checks = json.loads(row["checks"] or "{}")
        # The detector's coordinate-bearing screen can support a molecular component.
        # Its generic observed_component_score also includes other checks and is not reused.
        if checks.get("domain_architecture_screen") == "pass" and rule != "CURATED_ARCH_REVIEW":
            for hit in json.loads(row["matched_domains"] or "[]"):
                pos = coordinates(hit.get("start"), hit.get("end"), len(sequences.get(protein, "")))
                if not pos:
                    continue
                results[protein, rule].append(dict(state=PARTIAL, start=pos[0], end=pos[1],
                    mechanism=rule, source=f"{path.name}:{line}:matched_domains",
                    evidence_type="saved_domain_component", resolution="COMPONENT_SPECIFIC_MODEL" if
                    hit.get("hit_type") == "specific" else "REGIONAL_SEQUENCE_SUPPORT",
                    model=hit.get("accession", hit.get("name", "")), context=row["context_status"],
                    detector_checks=checks, saved_state=row["evaluation_status"]))
        if not row["catalytic_signature_status"] and not row["component_signature_evidence"]:
            continue
        pos = coordinates(row["start"], row["end"], len(sequences.get(protein, "")))
        if not pos or row["residues"] != sequences[protein][pos[0]-1:pos[1]]:
            continue
        results[protein, rule].append(dict(state=PRESCREEN, start=pos[0], end=pos[1], peptide=row["residues"],
            mechanism=rule, source=f"{path.name}:{line}", resolution="REGIONAL_SEQUENCE_SUPPORT",
            saved_state=row["catalytic_signature_status"], context=row["context_status"],
            detector_checks=row["checks"]))
    return results


def aligned_observations(anchor_table, sequences, candidates, expected):
    """Use reviewed, subgroup-specific anchors with exact full-length coordinate checks."""
    result, inputs = defaultdict(list), {}
    if not anchor_table:
        return result, inputs
    cache = {}
    for line, row in enumerate(read_rows(anchor_table, "\t"), 2):
        protein, rule = row["protein_id"], row["parent_rule_id"]
        if (protein, rule) not in expected or protein not in sequences:
            raise ValueError(f"Unknown candidate/rule in alignment anchor row {line}")
        if not row["evidence_reference"] or row["orthogroup"] != candidates[protein]["orthogroup"]:
            raise ValueError(f"Unscoped or uncited alignment anchor in row {line}")
        path = (anchor_table.parent / row["alignment"]).resolve()
        if path not in cache:
            cache[path] = fasta(path)
            inputs[str(path)] = digest(path)
        alignment = cache[path]
        aligned = alignment[protein]
        ref = alignment[row["reference_id"]]
        target_full, reference_full = aligned.replace("-", ""), ref.replace("-", "")
        if (len(aligned) != len(ref) or target_full != sequences[protein]
                or sequence_digest(reference_full) != row["reference_sha256"].lower()):
            raise ValueError(f"Alignment row {line} lacks an exact full-length coordinate map")
        pos = coordinates(row["reference_start"], row["reference_end"], len(reference_full))
        if not pos:
            raise ValueError(f"Invalid reference coordinates in alignment anchor row {line}")
        reference_cols = [i for i, residue in enumerate(ref) if residue != "-"]
        first, last = reference_cols[pos[0]-1], reference_cols[pos[1]-1]
        target_sites = aligned[first:last+1]
        if aligned[first] == "-" or aligned[last] == "-" or not target_sites.replace("-", ""):
            continue
        a = sum(ch != "-" for ch in aligned[:first]) + 1
        b = sum(ch != "-" for ch in aligned[:last+1])
        peptide = target_full[a-1:b]
        result[protein, rule].append(dict(state=PARTIAL, start=a, end=b, peptide=peptide, mechanism=rule,
            evidence_type="alignment_anchored", resolution="ALIGNMENT_SUPPORTED_COMPONENT",
            source=f"{anchor_table.name}:{line}", evidence_reference=row["evidence_reference"],
            reference_peptide=reference_full[pos[0]-1:pos[1]], alignment_columns=[first+1, last+1],
            alternative_type="alignment_anchored_alternative", orthogroup=row["orthogroup"]))
    return result, inputs


class MotifIndex:
    """One transaction per checked export. Reuse exact file and sequence contracts on resume."""

    def __init__(self, cache, sequences, reset=False):
        self.con = sqlite3.connect(cache)
        self.sequences = sequences
        self.con.executescript("""
            CREATE TABLE IF NOT EXISTS files(
                name TEXT PRIMARY KEY, sha TEXT NOT NULL, contract TEXT NOT NULL,
                row_count INTEGER NOT NULL, invalid_count INTEGER NOT NULL
            );
            CREATE TABLE IF NOT EXISTS motif(
                filename TEXT NOT NULL, line INTEGER NOT NULL, protein TEXT NOT NULL,
                motif TEXT NOT NULL, start INTEGER NOT NULL, end INTEGER NOT NULL,
                peptide TEXT NOT NULL, context TEXT NOT NULL, tier TEXT NOT NULL,
                PRIMARY KEY(filename, line)
            );
            CREATE INDEX IF NOT EXISTS motif_lookup ON motif(protein, motif);
        """)
        if reset:
            with self.con:
                self.con.execute("DELETE FROM motif")
                self.con.execute("DELETE FROM files")

    def index(self, directory, sequence_contract):
        index = directory / "index.tsv"
        if not index.is_file():
            with self.con:
                self.con.execute("DELETE FROM motif")
                self.con.execute("DELETE FROM files")
            return {"files": 0, "rows": 0, "invalid": 0}, {}
        files = keyed(read_rows(index, "\t"), "file")
        if {p.name for p in directory.glob("*.tsv")} - {"index.tsv"} != files.keys():
            raise ValueError(f"Motif index differs from the contents of {directory}")
        with self.con:
            obsolete = {name for (name,) in self.con.execute("SELECT name FROM files")} - files.keys()
            for name in obsolete:
                self.con.execute("DELETE FROM motif WHERE filename=?", (name,))
                self.con.execute("DELETE FROM files WHERE name=?", (name,))
        totals = Counter(files=len(files))
        hashes = {"index.tsv": digest(index)}
        for number, (name, item) in enumerate(sorted(files.items()), 1):
            path = directory / name
            sha = hashes[name] = digest(path)
            expected = int(item["annotation_rows"])
            prior = self.con.execute("SELECT sha, contract, row_count, invalid_count FROM files WHERE name=?",
                                     (name,)).fetchone()
            if prior and prior[:3] == (sha, sequence_contract, expected):
                count, invalid = prior[2:]
            else:
                count, invalid = self._ingest(path, item, expected, sha, sequence_contract)
            totals.update(rows=count, invalid=invalid)
            if number % 25 == 0 or number == len(files):
                print(f"Motif index {number}/{len(files)} families", flush=True)
        return dict(totals), hashes

    def _ingest(self, path, item, expected, sha, sequence_contract):
        count = invalid = 0
        with self.con, path.open(encoding="utf-8-sig", newline="") as stream:
            self.con.execute("DELETE FROM motif WHERE filename=?", (path.name,))
            reader = csv.reader(stream, delimiter="\t")
            header = next(reader)
            cols = [header.index(k) for k in ("family", "sequence_id", "motif_id", "start", "end",
                                              "peptide", "context_filter_status", "candidate_tier", "scan_scope")]
            buffer = []
            for row in reader:
                if not row:
                    continue
                count += 1
                if row[cols[1]] not in self.sequences:
                    continue
                family, protein, motif, start, end, peptide, context, tier, scope = (row[i] for i in cols)
                sequence = self.sequences[protein]
                pos = coordinates(start, end, len(sequence))
                if (not pos or sequence[pos[0]-1:pos[1]] != peptide or family != item["family"]
                        or scope != "adhesion_associated"):
                    invalid += 1
                    continue
                buffer.append((path.name, reader.line_num, protein, motif, *pos, peptide, context, tier))
                if len(buffer) >= 2000:
                    self.con.executemany("INSERT INTO motif VALUES (?,?,?,?,?,?,?,?,?)", buffer)
                    buffer.clear()
            self.con.executemany("INSERT INTO motif VALUES (?,?,?,?,?,?,?,?,?)", buffer)
            if count != expected:
                raise ValueError(f"Row count mismatch in {path.name}: {count}, expected {expected}")
            self.con.execute("INSERT OR REPLACE INTO files VALUES (?,?,?,?,?)",
                             (path.name, sha, sequence_contract, count, invalid))
        return count, invalid

    def evidence(self, protein, identifiers, start, end):
        if not identifiers:
            return []
        placeholders = ",".join("?" for _ in identifiers)
        rows = self.con.execute(f"""
            SELECT filename,line,motif,context,tier FROM motif
            WHERE protein=? AND motif IN ({placeholders}) AND start<=? AND end>=?
            ORDER BY filename,line
        """, (protein, *sorted(identifiers), start, end))
        return [{"ref": f"{name}:{line}", "motif_id": motif, "state": context, "tier": tier}
                for name, line, motif, context, tier in rows]

    def close(self):
        self.con.close()

