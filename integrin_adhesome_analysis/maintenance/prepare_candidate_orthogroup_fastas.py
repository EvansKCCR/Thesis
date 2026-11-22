#!/usr/bin/env python3
"""Materialize candidate_HOGS orthogroup membership as OG-specific input.faa files.

Uses the orthogroup member IDs in candidates/candidate_HOGs.tsv and retrieves
source sequences from the run's raw species FASTAs plus benchmark ID crosswalk.
No clustering, BLAST, orthology, or phylogeny is run. Existing result files are
never touched. --check-only reports mapping coverage without writing output.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

VERSION = '1.0'
AA = set('ACDEFGHIKLMNPQRSTVWYBXZJUO*')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for part in iter(lambda: f.read(1024 * 1024), b''):
            h.update(part)
    return h.hexdigest()


def tsv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def fasta_records(path):
    header, parts = None, []

    def record():
        if header is None:
            return None
        return header.split()[0], ''.join(parts).replace(' ', '').upper(), header

    with Path(path).open(encoding='utf-8-sig') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                item = record()
                if item:
                    yield item
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError(f'Empty FASTA identifier in {path}')
            elif header is None:
                raise ValueError(f'Sequence before first FASTA header: {path}')
            else:
                parts.append(''.join(line.split()))
    item = record()
    if item:
        yield item


def candidate_groups(path):
    rows = tsv(path)
    if not rows or 'Orthogroup' not in rows[0]:
        raise ValueError(f'{path} has no Orthogroup column')
    species_columns = [c for c in rows[0] if c != 'Orthogroup' and c != 'Matched_candidates']
    groups = {}
    for row in rows:
        og = row.get('Orthogroup', '').strip()
        if not re.fullmatch(r'OG\d+', og):
            raise ValueError(f'Invalid or missing orthogroup identifier: {og!r}')
        if og in groups:
            raise ValueError(f'Duplicate orthogroup row: {og}')
        members = []
        for species in species_columns:
            for ident in filter(None, (x.strip() for x in (row.get(species) or '').split(','))):
                if '__' not in ident:
                    raise ValueError(f'Member ID lacks species prefix: {og} {species} {ident}')
                prefix, protein = ident.split('__', 1)
                if prefix != species:
                    raise ValueError(f'Membership column/species prefix mismatch: {og} {species} {ident}')
                members.append((species, ident, protein))
        if not members:
            raise ValueError(f'Orthogroup contains no members: {og}')
        ids = [x[1] for x in members]
        if len(ids) != len(set(ids)):
            raise ValueError(f'Duplicate protein ID within orthogroup: {og}')
        groups[og] = members
    return groups, species_columns


def benchmark_sources(mapping_path, wanted):
    """Resolve OrthoFinder CD-HIT IDs to original benchmark FASTA records."""
    links = defaultdict(list)
    for row in tsv(mapping_path):
        prepared = row.get('prepared_id', '')
        if prepared in wanted:
            links[prepared].append((row.get('benchmark_id', ''), row.get('source_proteome', '')))
    missing = sorted(wanted - set(links))
    if missing:
        raise ValueError(f'{len(missing)} benchmark prepared IDs absent from identifier_mapping.tsv; examples: {missing[:10]}')
    for prepared, records in links.items():
        if any(not ident or not file for ident, file in records):
            raise ValueError(f'Incomplete benchmark ID mapping for {prepared}')
        if len({filename for _, filename in records}) != 1:
            raise ValueError(f'Benchmark representative maps to multiple source proteomes: {prepared}')
    return links


def source_layout(species_columns, target_dir, reference_dir, benchmark_dir):
    layout = {}
    for species in species_columns:
        if species.startswith('Bench_'):
            layout[species] = ('benchmark', None)
            continue
        if species in {'Sbovis', 'Scura', 'Shae', 'Sinter', 'Sjap', 'Sman', 'Srhoda'}:
            base = Path(target_dir)
        else:
            base = Path(reference_dir)
        matches = list(base.glob(species + '.faa')) + list(base.glob(species + '.fa')) + list(base.glob(species + '.fasta'))
        if len(matches) != 1:
            raise ValueError(f'Expected one raw source FASTA for {species} under {base}; found {len(matches)}')
        layout[species] = ('raw', matches[0])
    return layout


def fetch_raw(wanted, path, species):
    by_token = defaultdict(set)
    for member_id, bare in wanted:
        by_token[member_id].add(member_id)
        by_token[bare].add(member_id)
    found_candidates = defaultdict(list)
    for identifier, sequence, header in fasta_records(path):
        if not sequence:
            continue
        aliases = {identifier, *identifier.split('|')}
        gene_match = re.search(r'(?:^|\s)gene=([^\s]+)', header)
        # IDs can appear as gene:..., protein:... in FASTA header tokens; only
        # exact first-token/accession aliases are used, never approximate matching.
        matches = set()
        for alias in aliases:
            matches.update(by_token.get(alias, ()))
        exact = set(matches)
        if gene_match:
            matches.update(by_token.get(gene_match.group(1), ()))
        if not matches:
            continue
        if set(sequence) - AA:
            raise ValueError(f'Invalid residues in source {path} sequence {identifier}')
        for member_id in matches:
            found_candidates[member_id].append((identifier, sequence, member_id in exact))
    found = {}
    for member_id, options in found_candidates.items():
        direct = [item for item in options if item[2]]
        choices = direct or options
        # Source proteomes may label records by gene while supplying transcript
        # isoforms. When the orthogroup ID is the gene, choose longest sequence;
        # lexical transcript ID is a deterministic tie-breaker.
        choices.sort(key=lambda item: (-len(item[1]), item[0]))
        if direct and len({seq for _, seq, _ in direct}) > 1:
            raise ValueError(f'Conflicting exact source sequences map to {species} member {member_id}')
        found[member_id] = (choices[0][1], choices[0][0], 'exact_id' if direct else 'gene_id_longest_isoform')
    return found


def materialize(args):
    candidate_file = Path(args.candidates_dir) / 'candidate_HOGs.tsv'
    mapping_file = Path(args.benchmark_mapping)
    groups, species = candidate_groups(candidate_file)
    wanted = defaultdict(set)
    for entries in groups.values():
        for sp, ident, bare in entries:
            wanted[sp].add((ident, bare))
    layout = source_layout(species, args.target_proteomes, args.reference_proteomes, args.benchmark_proteomes)
    bench_wanted = {ident for sp, ids in wanted.items() if layout[sp][0] == 'benchmark' for ident, _ in ids}
    links = benchmark_sources(mapping_file, bench_wanted)
    source_records = {}
    source_hashes = {str(candidate_file.resolve()): sha(candidate_file), str(mapping_file.resolve()): sha(mapping_file)}

    for sp in species:
        mode, path = layout[sp]
        if mode == 'raw':
            resolved = fetch_raw(wanted[sp], path, sp)
            source_records[sp] = resolved
            source_hashes[str(path.resolve())] = sha(path)
        else:
            need = {ident: links[ident] for ident, _ in wanted[sp]}
            by_file = defaultdict(list)
            for prepared, records in need.items():
                for benchmark_id, source_file in records:
                    by_file[source_file].append((prepared, benchmark_id))
            resolved = {}
            for source_file, pairs in by_file.items():
                path = Path(args.benchmark_proteomes) / source_file
                if not path.is_file():
                    raise ValueError(f'Benchmark source FASTA missing: {path}')
                raw_wanted = [(prepared, benchmark_id) for prepared, benchmark_id in pairs]
                # Lookup raw benchmark identifiers directly, retaining the prepared ID as output key.
                raw = fetch_raw(raw_wanted, path, sp)
                for prepared, _ in pairs:
                    if prepared in raw:
                        seq = raw[prepared]
                        prior = resolved.get(prepared)
                        if prior is not None and prior[0] != seq[0]:
                            raise ValueError(f'Conflicting sequences for prepared benchmark protein {prepared}')
                        resolved[prepared] = seq
                source_hashes[str(path.resolve())] = sha(path)
            # Each CD-HIT representative may map to multiple exact raw IDs. At
            # least one mapped source sequence must resolve for every member.
            absent = sorted(set(need) - set(resolved))
            if absent:
                raise ValueError(f'{len(absent)} benchmark representatives lack a source sequence in {sp}; examples: {absent[:10]}')
            source_records[sp] = resolved

    missing = []
    all_sequences = {}
    for sp, ids in wanted.items():
        for ident, _ in ids:
            seq = source_records[sp].get(ident)
            if seq is None:
                missing.append((sp, ident))
            else:
                all_sequences[(sp, ident)] = seq
    if missing:
        raise ValueError(f'{len(missing)} candidate-HOG members were not found in raw proteomes; examples: {missing[:15]}')

    destination = Path(args.out).resolve()
    root = Path(args.workspace_root).resolve()
    if root not in destination.parents:
        raise ValueError(f'Output must remain under the Test_workflow workspace root: {root}')
    if destination.exists():
        if any(destination.iterdir()):
            raise ValueError(f'Output directory already exists and is nonempty; choose a new location: {destination}')
    if args.check_only:
        stats = {sp: len(ids) for sp, ids in wanted.items()}
        print(json.dumps(dict(status='inputs_valid', groups=len(groups),
                              members=sum(map(len, groups.values())), member_counts_by_species=stats,
                              groups_with_human_representative=sum(any(sp.startswith('Bench_Homo_sapiens') for sp, _, _ in entries) for entries in groups.values()),
                              missing_members=0, files_written=False, analysis_launched=False,
                              destination=str(destination)), indent=2))
        return

    destination.mkdir(parents=True, exist_ok=True)
    index = []
    source_map = []
    for og, entries in sorted(groups.items()):
        directory = destination / og
        directory.mkdir()
        input_path = directory / 'input.faa'
        with input_path.open('w', encoding='utf-8', newline='\n') as f:
            for sp, ident, _ in entries:
                seq = all_sequences[(sp, ident)]
                source_map.append(dict(orthogroup=og, species=sp, orthogroup_member_id=ident,
                                       source_protein_id=seq[1], sequence_selection=seq[2],
                                       sequence_length=len(seq[0])))
                f.write(f'>{ident}\n')
                sequence = seq[0]
                for pos in range(0, len(sequence), 80):
                    f.write(sequence[pos:pos+80] + '\n')
        human_ids = [ident for sp, ident, _ in entries if sp.startswith('Bench_Homo_sapiens')]
        index.append(dict(orthogroup=og, member_count=len(entries), species_count=len({e[0] for e in entries}),
                          human_representative_count=len(human_ids), human_representative_ids=';'.join(human_ids),
                          input_faa=str(input_path.relative_to(destination)).replace('\\', '/'), sha256=sha(input_path)))
    with (destination / 'index.tsv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(index[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(index)
    with (destination / 'sequence_source_map.tsv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(source_map[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(source_map)
    manifest = dict(version=VERSION, status='complete', created_utc=datetime.now(timezone.utc).isoformat(),
                    candidate_table=str(candidate_file.resolve()), candidate_table_sha256=source_hashes[str(candidate_file.resolve())],
                    benchmark_identifier_mapping=str(mapping_file.resolve()),
                    groups=len(groups), members=sum(map(len, groups.values())),
                    groups_with_human_representative=sum(bool(x['human_representative_count']) for x in index),
                    species=species, member_ids_preserved=True, original_orthology_unchanged=True,
                    source_files=source_hashes, sequence_source_map='sequence_source_map.tsv',
                    note='Exact identifier matches used directly. When orthogroup member ID matches gene= but source has transcripts, longest sequence selected with lexical transcript-ID tie-break.')
    (destination / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    print(f'Prepared {len(groups)} orthogroup input.faa files under {destination}')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidates-dir', required=True)
    p.add_argument('--target-proteomes', required=True)
    p.add_argument('--reference-proteomes', required=True)
    p.add_argument('--benchmark-proteomes', required=True)
    p.add_argument('--benchmark-mapping', required=True)
    p.add_argument('--workspace-root', required=True, help='Resolved Test_workflow workspace root; output must remain inside')
    p.add_argument('--out', required=True)
    p.add_argument('--check-only', action='store_true')
    args = p.parse_args(argv)
    try:
        materialize(args)
        return 0
    except (ValueError, OSError, KeyError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
