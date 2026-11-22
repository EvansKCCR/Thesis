#!/usr/bin/env python3
"""Post-hoc, species-scoped reciprocal BLAST against labelled calibrator controls.

Never modifies orthology/phylogeny inputs. RBH is limited to the supplied sequence
universe, not a claim of one-to-one evolutionary orthology. Python >=3.9; BLAST+;
openpyxl only for XLSX labels. --check-inputs performs no searches or writes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

VERSION = '1.2'
FIELDS = 'qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'.split()


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def stamp(message):
    print(f'{datetime.now(timezone.utc).isoformat()} | {message}', flush=True)


def fasta(path, qc_rows=None, role='protein'):
    records = {}
    header, parts = None, []

    def append():
        if header is None:
            return
        ident = header.split()[0]
        raw_seq = ''.join(parts).upper()
        terminal_stop_removed = raw_seq.endswith('*')
        seq = raw_seq.removesuffix('*')
        internal_stop_count = seq.count('*')
        seq = seq.replace('*', 'X')
        if not seq or set(seq) - set('ACDEFGHIKLMNPQRSTVWYBXZJUO'):
            raise ValueError(f'Invalid/empty/unaligned protein sequence: {path}: {ident}')
        if ident in records and records[ident] != seq:
            raise ValueError(f'Conflicting duplicate sequence ID: {path}: {ident}')
        records[ident] = seq
        if qc_rows is not None and (terminal_stop_removed or internal_stop_count):
            qc_rows.append(dict(role=role, input_file=str(Path(path).resolve()), protein_id=ident,
                                terminal_stop_removed=terminal_stop_removed,
                                internal_stops_masked_as_X=internal_stop_count,
                                resulting_length=len(seq)))

    with Path(path).open(encoding='utf-8-sig') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                append()
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError(f'Empty FASTA header: {path}')
            elif header is None:
                raise ValueError(f'Sequence before FASTA header: {path}')
            else:
                parts.append(''.join(line.split()))
    append()
    if not records:
        raise ValueError(f'No sequences: {path}')
    return records


def table(path):
    path = Path(path)
    if path.suffix.lower() == '.xlsx':
        from openpyxl import load_workbook
        book = load_workbook(path, read_only=True, data_only=True)
        try:
            values = iter(book.active.values)
            header = [str(x or '').strip() for x in next(values)]
            return [dict(zip(header, (str(x).strip() if x is not None else '' for x in row)))
                    for row in values if any(x is not None for x in row)]
        finally:
            book.close()
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=',' if path.suffix.lower() == '.csv' else '\t'))


def bind_labels(sequences, rows):
    by_id = {}
    for row in rows:
        key = row.get('accession') or row.get('protein_id')
        if not key or key in by_id:
            raise ValueError(f'Missing/duplicate label accession or protein_id: {key}')
        by_id[key] = row
    result = {}
    used = set()
    for ident in sequences:
        keys = [ident] if ident in by_id else [x for x in ident.split('|') if x in by_id]
        if len(keys) != 1 or keys[0] in used:
            raise ValueError(f'Calibrator must map to one unique label row: {ident}')
        used.add(keys[0])
        row = dict(by_id[keys[0]])
        label = row.get('class', '').casefold()
        if label == 'positive control':
            row['control_role'] = 'positive'
        elif 'negative' in label:
            row['control_role'] = 'negative'
        else:
            raise ValueError(f'Unrecognized control class for {ident}: {row.get("class")}')
        result[ident] = row
    if used != set(by_id):
        raise ValueError('Label rows missing from calibrator FASTA; supply the matching complete control panel')
    return result


def load_groups(directory, species_map=None, qc_rows=None):
    directory = Path(directory)
    inputs = sorted(directory.glob('OG*/input.faa'))
    layout = 'selected_phylogeny_inputs'
    if not inputs:
        inputs = sorted(p for p in directory.glob('OG*')
                        if p.is_file() and p.suffix.lower() in {'.fa', '.faa', '.fasta'})
        layout = 'orthogroup_fastas'
    if not inputs:
        raise ValueError(f'No OG*/input.faa or OG*.fa[a/sta] files: {directory}')
    mapping = {}
    if species_map:
        for row in table(species_map):
            ident, species = row.get('protein_id'), row.get('species')
            if not ident or not species or ident in mapping:
                raise ValueError('Species map needs unique protein_id and nonempty species')
            mapping[ident] = species
    members, sources, group_ids = {}, {}, set()
    for path in inputs:
        group = path.parent.name if path.name == 'input.faa' else path.stem
        if group in group_ids:
            raise ValueError(f'Multiple input FASTAs for {group}')
        group_ids.add(group)
        sources[str(path.resolve())] = digest(path)
        for ident, seq in fasta(path, qc_rows, role=group).items():
            if ident in members:
                raise ValueError(f'Protein ID occurs in multiple orthogroups: {ident}')
            species = mapping.get(ident) if species_map else ident.split('__', 1)[0] if '__' in ident else ''
            if not species:
                raise ValueError(f'Cannot determine species: {ident}; supply --species-map TSV (protein_id, species)')
            members[ident] = dict(sequence=seq, species=species, orthogroup=group)
    return members, sources, layout


def write_table(path, fields, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def write_target_recovery(out, pairs, labels, target_species, group_count):
    """Summarize positive calibrator recovery in the explicitly selected targets."""
    positive_ids={ident for ident,label in labels.items() if label['control_role']=='positive'}
    if not positive_ids:
        raise ValueError('No positive calibrators available for target recovery denominator')
    by_species=[]
    recovered_all=set()
    for species in target_species:
        species_rows=[row for row in pairs if row['species']==species]
        recovered={row['calibrator_id'] for row in species_rows
                   if row.get('positive_identity_support') and row['calibrator_id'] in positive_ids}
        recovered_all.update(recovered)
        groups=sorted({row.get('orthogroup','') for row in species_rows
                       if row.get('positive_identity_support') and row['calibrator_id'] in positive_ids
                       and row.get('orthogroup')})
        by_species.append(dict(species=species,positive_controls_total=len(positive_ids),
            positive_controls_recovered=len(recovered),recovery_fraction=len(recovered)/len(positive_ids),
            recovery_percent=100*len(recovered)/len(positive_ids),orthogroups_with_positive_rbh=len(groups),
            recovered_calibrator_ids=';'.join(sorted(recovered)),orthogroups=';'.join(groups)))
    rows=list(by_species)
    rows.append(dict(species='ANY_CONFIGURED_TARGET',positive_controls_total=len(positive_ids),
        positive_controls_recovered=len(recovered_all),recovery_fraction=len(recovered_all)/len(positive_ids),
        recovery_percent=100*len(recovered_all)/len(positive_ids),
        orthogroups_with_positive_rbh=len({row.get('orthogroup','') for row in pairs
            if row.get('positive_identity_support') and row['calibrator_id'] in positive_ids
            and row.get('species') in target_species and row.get('orthogroup')}),
        recovered_calibrator_ids=';'.join(sorted(recovered_all)),orthogroups=''))
    write_table(out/'target_recovery_by_species.tsv',
        ['species','positive_controls_total','positive_controls_recovered','recovery_fraction',
         'recovery_percent','orthogroups_with_positive_rbh','recovered_calibrator_ids','orthogroups'],rows)
    combined=rows[-1]
    summary=dict(status='complete',target_species=list(target_species),candidate_orthogroups=group_count,
        positive_calibrators=len(positive_ids),positive_calibrators_recovered=combined['positive_controls_recovered'],
        recovery_fraction=combined['recovery_fraction'],recovery_percent=combined['recovery_percent'],
        by_species=by_species,
        definition='Percentage of labelled positive calibrator proteins with a strict unique reciprocal-best-hit match to a member of a candidate orthogroup in the configured target proteome(s). A sequence-similarity hypothesis, not experimentally confirmed target identity or a population sensitivity estimate.')
    (out/'target_recovery_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    table_html='<table><thead><tr><th>Target</th><th>Positive controls recovered</th><th>Recovery</th><th>Candidate orthogroups</th></tr></thead><tbody>'
    table_html+=''.join('<tr><td>'+html.escape(str(row['species']))+'</td><td>'+str(row['positive_controls_recovered'])+'/'+str(row['positive_controls_total'])+'</td><td>'+f"{row['recovery_percent']:.1f}%"+'</td><td>'+str(row['orthogroups_with_positive_rbh'])+'</td></tr>' for row in rows)
    report='<!doctype html><html><head><meta charset="utf-8"><title>Target adhesome calibrator recovery</title></head><body>'
    report+='<h1>Target positive-control homolog recovery</h1><p>'+html.escape(summary['definition'])+'</p>'+table_html+'</tbody></table>'
    report+='</body></html>\n'
    (out/'target_recovery_report.html').write_text(report,encoding='utf-8')
    return summary


def write_fasta(path, records):
    with path.open('w', encoding='utf-8') as f:
        for ident, seq in records:
            f.write(f'>{ident}\n{seq}\n')


def parse_hits(path):
    hits = defaultdict(dict)
    with path.open(encoding='utf-8') as f:
        for line in f:
            if not line.strip():
                continue
            cells = line.rstrip().split('\t')
            if len(cells) != len(FIELDS):
                raise ValueError(f'Malformed BLAST output: {path}')
            hit = dict(zip(FIELDS, cells))
            for key in FIELDS[2:]:
                hit[key] = float(hit[key])
                if not math.isfinite(hit[key]):
                    raise ValueError(f'Nonfinite BLAST metric: {path}')
            for prefix in ('q', 's'):
                lo, hi = sorted([hit[prefix + 'start'], hit[prefix + 'end']])
                if not 1 <= lo <= hi <= hit[prefix + 'len']:
                    raise ValueError(f'Invalid BLAST coordinates: {path}')
                hit[prefix + 'cov'] = 100 * (hi - lo + 1) / hit[prefix + 'len']
            q, s = hit['qseqid'], hit['sseqid']
            if s not in hits[q] or hit['bitscore'] > hits[q][s]['bitscore']:
                hits[q][s] = hit
    return {q: sorted(values.values(), key=lambda h: (-h['bitscore'], h['evalue'], h['sseqid']))
            for q, values in hits.items()}


def passes(hit, args):
    return (hit['evalue'] <= args.evalue and hit['pident'] >= args.min_identity
            and hit['qcov'] >= args.min_qcov and hit['scov'] >= args.min_scov)


def tied(hits, gap):
    return len(hits) > 1 and hits[0]['bitscore'] - hits[1]['bitscore'] <= gap + 1e-8


def classify(query, forward, reverse, args):
    """Rank all returned hits BEFORE coverage filtering; never promote a runner-up."""
    if not forward:
        return 'no_hit'
    best = forward[0]
    if not passes(best, args):
        return 'forward_below_threshold'
    if tied(forward, args.min_bit_gap):
        return 'ambiguous_forward'
    back = reverse.get(best['sseqid'], [])
    if not back:
        return 'no_reverse_hit'
    if not passes(back[0], args):
        return 'reverse_below_threshold'
    if tied(back, args.min_bit_gap):
        return 'ambiguous_reverse'
    return 'reciprocal_unique' if back[0]['sseqid'] == query else 'nonreciprocal'


def command_step(key, command, output_files, out, resume):
    """Reuse only complete, hash-verified commands under the unchanged run contract."""
    checkpoint = out / f'{key}.done.json'
    if resume and checkpoint.is_file():
        saved = json.loads(checkpoint.read_text())
        if saved['command'] == command and all(p.is_file() and digest(p) == saved['outputs'].get(p.name)
                                               for p in output_files):
            stamp(f'REUSE {key}')
            return
    stamp(f'START {key}')
    with (out / f'{key}.log').open('w', encoding='utf-8') as log:
        log.write(json.dumps(command) + '\n')
        log.flush()
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    if not all(p.is_file() for p in output_files):
        raise ValueError(f'Missing outputs from {key}')
    checkpoint.write_text(json.dumps(dict(command=command, outputs={p.name: digest(p) for p in output_files}), indent=2))
    stamp(f'COMPLETE {key}')


def pair_row(cal_id, cal, species, forward, reverse, labels, members, args):
    status = classify(cal_id, forward, reverse, args)
    row = dict(calibrator_id=cal, species=species, status=status, **labels[cal])
    row['family'] = labels[cal].get('family') or labels[cal].get('expected_family', '')
    if forward:
        hit = forward[0]
        target = members[hit['sseqid']]
        row.update(member_id=target['original_id'], orthogroup=target['orthogroup'])
        row['forward_top_ids'] = ';'.join(members[h['sseqid']]['original_id'] for h in forward
                                       if forward[0]['bitscore'] - h['bitscore'] <= args.min_bit_gap + 1e-8)
        row['forward_bit_gap'] = forward[0]['bitscore'] - forward[1]['bitscore'] if len(forward) > 1 else ''
        back = reverse.get(hit['sseqid'], [])
        for prefix, h in [('forward', hit), ('reverse', back[0] if back else None)]:
            if h:
                for field in ['pident', 'evalue', 'bitscore', 'qcov', 'scov']:
                    row[prefix + '_' + field] = h[field]
        if back:
            row['reverse_top_internal_ids'] = ';'.join(h['sseqid'] for h in back
                                     if back[0]['bitscore'] - h['bitscore'] <= args.min_bit_gap + 1e-8)
            row['reverse_bit_gap'] = back[0]['bitscore'] - back[1]['bitscore'] if len(back) > 1 else ''
    row['positive_identity_support'] = status == 'reciprocal_unique' and row['control_role'] == 'positive'
    row['negative_control_flag'] = status == 'reciprocal_unique' and row['control_role'] == 'negative'
    return row


def group_rows(members, pairs):
    groups = defaultdict(list)
    for member in members.values():
        groups[member['orthogroup']].append(member)
    by_group = defaultdict(list)
    for pair in pairs:
        if pair.get('orthogroup'):
            by_group[pair['orthogroup']].append(pair)
    for group, seqs in sorted(groups.items()):
        rows = by_group[group]
        positives = [r for r in rows if r['positive_identity_support']]
        negatives = [r for r in rows if r['negative_control_flag']]
        names = sorted({r.get('protein_name', '') or r['calibrator_id'] for r in positives})
        status = ('conflicting_positive_and_negative_support' if positives and negatives else
                  'multiple_positive_identity_hypotheses' if len(names) > 1 else
                  'positive_identity_hypothesis' if names else
                  'negative_control_support_only' if negatives else 'no_unique_reciprocal_support')
        yield dict(orthogroup=group, members=len(seqs), species=len({m['species'] for m in seqs}),
                   annotation_status=status, positive_calibrators=';'.join(sorted({r['calibrator_id'] for r in positives})),
                   positive_protein_names=';'.join(names),
                   positive_family_labels=';'.join(sorted({r['family'] for r in positives if r['family']})),
                   negative_calibrators=';'.join(sorted({r['calibrator_id'] for r in negatives})),
                   positive_reciprocal_pairs=len(positives), negative_reciprocal_pairs=len(negatives),
                   ambiguous_pairs=sum(r['status'].startswith('ambiguous') for r in rows))


def homology_rows(forward, reverse, calibrators, members, sequences, labels, args):
    """Retain every observed member/control pair, not just one best hit per control.

    A pooled search is equivalent to scanning the input FASTAs for hit discovery:
    no orthogroup is dropped, and no cross-group ranking is used to gate homology.
    Reciprocal best-hit status is an additional field, never a homology requirement.
    """
    fwd = {(c, h['sseqid']): h for c, hs in forward.items() for h in hs}
    rev = {(h['sseqid'], member): h for member, hs in reverse.items() for h in hs}
    for c, member in sorted(fwd.keys() | rev.keys()):
        ident, m = calibrators[c], members[member]
        label = labels[ident]
        fh, rh = fwd.get((c, member)), rev.get((c, member))
        observed = [h for h in (fh, rh) if h is not None]
        qualifying = [h for h in observed if passes(h, args)]
        human = 'homo_sapiens' in m['species'].casefold()
        strong = human and any(h['pident'] >= args.human_min_identity for h in qualifying)
        row = dict(orthogroup=m['orthogroup'], species=m['species'], member_id=m['original_id'],
                   calibrator_id=ident, control_role=label['control_role'], genes=label.get('genes', ''),
                   protein_name=label.get('protein_name', ''),
                   family=label.get('family') or label.get('expected_family', ''),
                   is_human_representative=human, homology_support=bool(qualifying),
                   strong_human_identity_support=strong,
                   full_sequence_identical=sequences[ident] == m['sequence'],
                   forward_passes=bool(fh and passes(fh, args)), reverse_passes=bool(rh and passes(rh, args)))
        # Forward is indexed by species in run(); all ranks for this calibrator
        # here belong to one species. Keep the true species-wide RBH comparison.
        ranked = forward.get(c, [])
        row['reciprocal_status'] = (classify(c, ranked, reverse, args)
                                    if ranked and ranked[0]['sseqid'] == member else 'not_forward_best')
        for prefix, h in [('forward', fh), ('reverse', rh)]:
            for field in ('pident', 'evalue', 'bitscore', 'qcov', 'scov'):
                row[prefix + '_' + field] = h[field] if h else ''
        yield row


HOMOLOGY_FIELDS = ['orthogroup', 'species', 'member_id', 'calibrator_id', 'control_role',
                   'genes', 'protein_name', 'family', 'is_human_representative', 'homology_support',
                   'strong_human_identity_support', 'full_sequence_identical', 'forward_passes',
                   'reverse_passes', 'reciprocal_status'] + [p + '_' + k for p in ('forward', 'reverse')
                   for k in ('pident', 'evalue', 'bitscore', 'qcov', 'scov')]


def add_homology_summary(groups, members, rows):
    by_group = defaultdict(list)
    humans = defaultdict(list)
    for m in members.values():
        if 'homo_sapiens' in m['species'].casefold():
            humans[m['orthogroup']].append(m['original_id'])
    for row in rows:
        by_group[row['orthogroup']].append(row)
    for group in groups:
        observed = by_group[group['orthogroup']]
        human = [r for r in observed if r['is_human_representative']]
        strong = [r for r in human if r['strong_human_identity_support']]
        positive = [r for r in strong if r['control_role'] == 'positive']
        negative = [r for r in strong if r['control_role'] == 'negative']
        all_positive = [r for r in observed if r['homology_support'] and r['control_role'] == 'positive']
        all_negative = [r for r in observed if r['homology_support'] and r['control_role'] == 'negative']
        group['reciprocal_annotation_status'] = group.get('annotation_status', '')
        group['annotation_status'] = ('mixed_positive_negative_calibrator_homology' if all_positive and all_negative else
                                      'positive_calibrator_homology' if all_positive else
                                      'negative_calibrator_homology' if all_negative else 'no_qualifying_calibrator_homology')
        group.update(human_representative_ids=';'.join(sorted(humans[group['orthogroup']])),
                     human_homology_status=('no_human_representative' if not humans[group['orthogroup']] else
                         'mixed_positive_negative_homology' if positive and negative else
                         'positive_control_homology' if positive else 'negative_control_homology' if negative else
                         'below_human_identity_coverage_or_evalue_threshold' if human else 'no_detected_calibrator_homology'),
                     human_max_observed_identity=max((float(r[p + '_pident']) for r in human for p in ('forward', 'reverse')
                                                     if r[p + '_pident'] != ''), default=''),
                     human_positive_calibrators=';'.join(sorted({r['calibrator_id'] for r in positive})),
                     human_positive_protein_names=';'.join(sorted({r['protein_name'] for r in positive if r['protein_name']})),
                     human_negative_calibrators=';'.join(sorted({r['calibrator_id'] for r in negative})),
                     human_negative_protein_names=';'.join(sorted({r['protein_name'] for r in negative if r['protein_name']})),
                     human_strong_homology_pairs=len(strong),
                     positive_homology_protein_names=';'.join(sorted({r['protein_name'] for r in all_positive if r['protein_name']})),
                     negative_homology_protein_names=';'.join(sorted({r['protein_name'] for r in all_negative if r['protein_name']})),
                     positive_homology_calibrators=';'.join(sorted({r['calibrator_id'] for r in observed
                                             if r['homology_support'] and r['control_role'] == 'positive'})),
                     negative_homology_calibrators=';'.join(sorted({r['calibrator_id'] for r in observed
                                             if r['homology_support'] and r['control_role'] == 'negative'})))
    return groups


def verify_search_source(source, contract, sequences, originals, calibrators, members, species):
    """Read-only adoption of complete searches, including moved-machine results."""
    source = Path(source).resolve()
    saved = json.loads((source / 'contract.json').read_text())
    # Absolute source paths can differ after transfer; compare group IDs + bytes.
    def group_hashes(entries):
        result = {}
        for path, sha in entries.items():
            p = Path(path.replace('\\', '/'))
            key = p.parent.name if p.name == 'input.faa' else p.stem
            if key in result:
                raise ValueError('Duplicate source orthogroup in saved contract')
            result[key] = sha
        return result
    if group_hashes(saved['groups']) != group_hashes(contract['groups']):
        raise ValueError('Saved searches do not match current orthogroup input.faa files')
    for key in ('calibrators_sha256', 'labels_sha256', 'species_map_sha256', 'target_species'):
        if saved.get(key) != contract.get(key):
            raise ValueError(f'Saved search input changed: {key}')
    if float(saved['thresholds']['evalue']) < contract['thresholds']['evalue']:
        raise ValueError('Saved search E-value was stricter; fresh BLAST required for the requested cutoff')
    expected_cal = {c: sequences[ident] for c, ident in calibrators.items()}
    if fasta(source / 'calibrators.faa') != expected_cal:
        raise ValueError('Saved calibrator FASTA/identifier order mismatch')
    if fasta(source / 'members.faa') != {c: m['sequence'] for c, m in members.items()}:
        raise ValueError('Saved member FASTA/identifier order mismatch')
    if {r['internal_id']: r['calibrator_id'] for r in table(source / 'calibrator_map.tsv')} != calibrators:
        raise ValueError('Saved calibrator map mismatch')
    expected = {c: (m['original_id'], m['species'], m['orthogroup']) for c, m in members.items()}
    actual = {r['internal_id']: (r['original_id'], r['species'], r['orthogroup']) for r in table(source / 'member_map.tsv')}
    if expected != actual or len(originals) != len(actual):
        raise ValueError('Saved member map mismatch')
    hashes = {}
    for number, name in enumerate(species, 1):
        expected = {c: m['sequence'] for c, m in members.items() if m['species'] == name}
        if fasta(source / f'species_{number:03d}.faa') != expected:
            raise ValueError(f'Saved species search universe mismatch: {name}')
    for key in ['reverse_all'] + [f'forward_{i:03d}' for i in range(1, len(species) + 1)]:
        path = source / f'{key}.tsv'
        checkpoint = json.loads((source / f'{key}.done.json').read_text())
        sha = digest(path)
        if checkpoint['outputs'].get(path.name) != sha:
            raise ValueError(f'Unverified or incomplete saved search: {key}')
        command = checkpoint['command']
        def option(name):
            return command[command.index(name) + 1]
        expected_count = len(calibrators) if key == 'reverse_all' else sum(
            m['species'] == species[int(key.split('_')[1]) - 1] for m in members.values())
        if (option('-outfmt') != '6 ' + ' '.join(FIELDS) or option('-max_hsps') != '1'
                or int(option('-max_target_seqs')) < expected_count
                or float(option('-evalue')) < contract['thresholds']['evalue']):
            raise ValueError(f'Incompatible/truncated saved search settings: {key}')
        hashes[path.name] = sha
    return dict(directory=str(source), search_sha256=hashes, contract_sha256=digest(source / 'contract.json'))


def run(args):
    sequence_qc = []
    sequences = fasta(args.calibrators, sequence_qc, role='calibrator')
    labels = bind_labels(sequences, table(args.labels))
    originals, sources, layout = load_groups(args.groups_dir, args.species_map, sequence_qc)
    all_species=sorted({m['species'] for m in originals.values()})
    requested_species=list(dict.fromkeys(args.target_species or []))
    if args.target_species and len(requested_species)!=len(args.target_species):
        raise ValueError('Duplicate --target-species value')
    if requested_species:
        originals={ident:member for ident,member in originals.items() if member['species'] in set(requested_species)}
        if not originals:raise ValueError('No target members in selected candidate orthogroups')
    species = sorted({m['species'] for m in originals.values()})
    target_species=sorted(requested_species)
    contract = dict(version=VERSION, script_sha256=digest(__file__), groups=sources,
                    calibrators_sha256=digest(args.calibrators), labels_sha256=digest(args.labels),
                    species_map_sha256=digest(args.species_map) if args.species_map else None,
                    target_species=target_species,
                    thresholds={k: getattr(args, k) for k in ('evalue', 'min_identity', 'min_qcov', 'min_scov', 'min_bit_gap', 'human_min_identity')})
    summary = dict(groups=len(sources), members=len(originals), species=species,
                   calibrators=len(sequences), control_counts=dict(Counter(r['control_role'] for r in labels.values())),
                   input_layout=layout, scope='supplied_groups_only_per_species_vs_all_calibrators',
                   interpretation='Unique reciprocal sequence similarity within supplied panels; not established one-to-one orthology')
    if args.check_inputs:
        print(json.dumps(dict(summary,target_species=target_species,
                              analysis_launched=False, files_written=False), indent=2))
        return
    calibrators = {f'C{i:07d}': ident for i, ident in enumerate(sequences, 1)}
    members = {f'M{i:07d}': dict(m, original_id=ident) for i, (ident, m) in enumerate(originals.items(), 1)}
    source = Path(args.reuse_searches).resolve() if args.reuse_searches else None
    if source:
        stamp('VERIFY saved searches against each orthogroup input.faa')
        contract['reused_searches'] = verify_search_source(source, contract, sequences, originals, calibrators, members, species)
    else:
        for tool in ('blastp', 'makeblastdb'):
            if not shutil.which(tool):
                raise ValueError(f'Install NCBI BLAST+ and put {tool} on PATH')
    out = Path(args.out).resolve()
    if source and (out == source or source in out.parents):
        raise ValueError('Reused search source must remain unchanged; choose a separate output directory')
    for protected in (Path(args.groups_dir).resolve(), Path(args.calibrators).resolve().parent):
        if out == protected or protected in out.parents:
            raise ValueError('Output must be separate from sequence input directories')
    if out.exists() and any(out.iterdir()):
        if not args.resume or not (out / 'contract.json').is_file():
            raise ValueError('Output exists: use a fresh directory or --resume for a matching checkpoint')
        if json.loads((out / 'contract.json').read_text()) != contract:
            raise ValueError('Input/code/threshold contract changed; use a fresh output directory')
    out.mkdir(parents=True, exist_ok=True)
    (out / 'contract.json').write_text(json.dumps(contract, indent=2))
    versions = (json.loads((source / 'tool_versions.json').read_text()) if source else
                {tool: subprocess.check_output([tool, '-version'], text=True).strip() for tool in ('blastp', 'makeblastdb')})
    if (out / 'tool_versions.json').is_file() and json.loads((out / 'tool_versions.json').read_text()) != versions:
        raise ValueError('BLAST version changed; use a fresh output directory')
    (out / 'tool_versions.json').write_text(json.dumps(versions, indent=2))
    write_table(out / 'sequence_qc.tsv',
                ['role', 'input_file', 'protein_id', 'terminal_stop_removed',
                 'internal_stops_masked_as_X', 'resulting_length'], sequence_qc)
    write_table(out / 'calibrator_map.tsv', ['internal_id', 'calibrator_id', 'control_role', 'class', 'accession', 'genes', 'protein_name'],
                [dict(internal_id=c, calibrator_id=ident, **labels[ident]) for c, ident in calibrators.items()])
    write_table(out / 'member_map.tsv', ['internal_id', 'original_id', 'orthogroup', 'species'],
                [dict(internal_id=c, **m) for c, m in members.items()])
    cal_fasta, member_fasta = out / 'calibrators.faa', out / 'members.faa'
    if not source:
        write_fasta(cal_fasta, ((c, sequences[ident]) for c, ident in calibrators.items()))
        write_fasta(member_fasta, ((c, m['sequence']) for c, m in members.items()))

    def database(key, path):
        prefix = out / key
        command_step(key, ['makeblastdb', '-in', str(path), '-dbtype', 'prot', '-blastdb_version', '4', '-out', str(prefix)],
                     [Path(str(prefix) + suffix) for suffix in ('.pin', '.phr', '.psq')], out, args.resume)
        return prefix

    def search(key, query, db, count):
        output = out / f'{key}.tsv'
        command_step(key, ['blastp', '-query', str(query), '-db', str(db), '-out', str(output),
                          '-evalue', str(args.evalue), '-num_threads', str(args.threads),
                          '-max_target_seqs', str(max(5, count)), '-max_hsps', '1', '-outfmt', '6 ' + ' '.join(FIELDS)],
                     [output], out, args.resume)
        return parse_hits(output)

    if source:
        reverse = parse_hits(source / 'reverse_all.tsv')
    else:
        cal_db = database('calibrator_db', cal_fasta)
        reverse = search('reverse_all', member_fasta, cal_db, len(calibrators))
    if any(q not in members or any(h['sseqid'] not in calibrators for h in hs) for q, hs in reverse.items()):
        raise ValueError('Reverse BLAST IDs do not match the input universe')
    pairs, homologues = [], []
    for number, name in enumerate(species, 1):
        stamp(f'SPECIES {number}/{len(species)} {name}')
        selected = {c: m for c, m in members.items() if m['species'] == name}
        if source:
            forward = parse_hits(source / f'forward_{number:03d}.tsv')
        else:
            target = out / f'species_{number:03d}.faa'
            write_fasta(target, ((c, m['sequence']) for c, m in selected.items()))
            db = database(f'species_{number:03d}_db', target)
            forward = search(f'forward_{number:03d}', cal_fasta, db, len(selected))
        if any(q not in calibrators or any(h['sseqid'] not in selected for h in hs) for q, hs in forward.items()):
            raise ValueError('Forward BLAST IDs do not match the species universe')
        if not args.initial_rbh_only:
            homologues.extend(homology_rows(forward, {k: hs for k, hs in reverse.items() if k in selected},
                                           calibrators, members, sequences, labels, args))
        for c, ident in calibrators.items():
            row = pair_row(c, ident, name, forward.get(c, []), reverse, labels, members, args)
            ids = row.pop('reverse_top_internal_ids', '')
            row['reverse_top_calibrators'] = ';'.join(calibrators[x] for x in ids.split(';') if x)
            target_id = forward.get(c, [{}])[0].get('sseqid')
            row['full_sequence_identical'] = bool(target_id and sequences[ident] == members[target_id]['sequence'])
            pairs.append(row)
    fields = ['calibrator_id', 'control_role', 'class', 'genes', 'protein_name', 'family', 'species', 'orthogroup',
              'member_id', 'status', 'positive_identity_support', 'negative_control_flag', 'full_sequence_identical',
              'forward_top_ids', 'reverse_top_calibrators', 'forward_bit_gap', 'reverse_bit_gap']
    fields += [p + '_' + k for p in ('forward', 'reverse') for k in ('pident', 'evalue', 'bitscore', 'qcov', 'scov')]
    write_table(out / 'calibrator_species_matches.tsv', fields, pairs)
    groups = list(group_rows(members, pairs))
    if not args.initial_rbh_only:
        write_table(out / 'member_calibrator_homology.tsv', HOMOLOGY_FIELDS, homologues)
        groups = add_homology_summary(groups, members, homologues)
        human_fields = ['orthogroup'] + [k for k in groups[0] if k.startswith('human_')]
        write_table(out / 'human_representative_annotations.tsv', human_fields, groups)
    write_table(out / 'orthogroup_annotations.tsv', list(groups[0]), groups)
    if target_species:
        recovery=write_target_recovery(out,pairs,labels,target_species,len(groups))
        summary['target_recovery']=recovery
    summary.update(status='complete', pair_status_counts=dict(Counter(r['status'] for r in pairs)),
                   group_status_counts=dict(Counter(g['annotation_status'] for g in groups)), tool_versions=versions,
                   annotation_policy='initial_strict_reciprocal_best_hit' if args.initial_rbh_only else 'all_pair_homology_with_separate_RBH_and_human_identity_summaries',
                   searches_reused_from=str(source) if source else None)
    if not args.initial_rbh_only:
        summary.update(human_homology_status_counts=dict(Counter(g['human_homology_status'] for g in groups)),
                       homology_pairs=len(homologues),
                       strong_human_homology_pairs=sum(r['strong_human_identity_support'] for r in homologues),
                       human_min_identity=args.human_min_identity)
    (out / 'summary.json').write_text(json.dumps(summary, indent=2))
    stamp(f'COMPLETE: {out}; {len(groups)} orthogroups; no original results modified')


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--groups-dir', required=True, help='Directory containing OG*/input.faa or OG*.fa[a/sta]')
    p.add_argument('--calibrators', required=True, help='Complete calibration FASTA including negative competitors')
    p.add_argument('--labels', required=True, help='XLSX/CSV/TSV: accession or protein_id, class; optional genes/protein_name/family')
    p.add_argument('--species-map', help='Optional protein_id/species TSV; otherwise use species__protein headers')
    p.add_argument('--target-species',action='append',default=[],
                   help='Restrict homology scoring and recovery reporting to this species code; repeat for each target')
    p.add_argument('--out', required=True)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--evalue', type=float, default=1e-5)
    p.add_argument('--min-identity', type=float, default=25)
    p.add_argument('--min-qcov', type=float, default=50)
    p.add_argument('--min-scov', type=float, default=50)
    p.add_argument('--min-bit-gap', type=float, default=0, help='Minimum score separation; ties always ambiguous')
    p.add_argument('--human-min-identity', type=float, default=70, help='Human representative homology summary: minimum BLAST percent identity (not percent positives); coverage and E-value filters also apply')
    p.add_argument('--reuse-searches', help='Reannotate verified completed searches from this directory without launching BLAST; requires a separate --out')
    p.add_argument('--initial-rbh-only', action='store_true', help='Emit only the original strict reciprocal-best-hit orthogroup annotations; omit expanded all-hit homology reports')
    p.add_argument('--check-inputs', action='store_true', help='Read-only preflight; no BLAST, no output files')
    p.add_argument('--resume', action='store_true', help='Reuse verified completed searches under the same input/settings contract')
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.threads < 1 or not math.isfinite(args.evalue) or args.evalue <= 0 or not math.isfinite(args.min_bit_gap) or args.min_bit_gap < 0:
            raise ValueError('Threads/evalue must be positive and bit gap finite/nonnegative')
        if any(not 0 <= getattr(args, k) <= 100 for k in ('min_identity', 'min_qcov', 'min_scov', 'human_min_identity')):
            raise ValueError('Identity and coverage thresholds must be percentages in [0,100]')
        run(args)
        return 0
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError, ImportError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
