"""Use observed public reference architectures to audit Stage 2 family assignments."""

from collections import defaultdict
import csv
from dataclasses import dataclass
import json
import re
from urllib.error import URLError
from urllib.parse import urlparse
from urllib.request import Request, urlopen

from architecture_assessment import HIT
from family_identity import observed_text


PROVIDERS = {'pfam', 'cdd', 'smart'}
FIELDS = ('reference_id', 'family', 'putative_protein_name', 'role', 'literature_url', 'source',
          'domain_accession', 'domain_name', 'start', 'end', 'reference_length', 'record_url', 'release')
MIN_SCORE = 0.75
MIN_COVERAGE = 0.70
MIN_MARGIN = 0.12


def read_rows(path, fields):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t' if path.suffix.lower() == '.tsv' else ',')
        if not reader.fieldnames or not set(fields) <= set(reader.fieldnames):
            raise ValueError(f'{path}: expected columns {", ".join(fields)}')
        return list(reader)


def model(accession):
    accession = accession.strip().split('.')[0].casefold()
    if re.fullmatch(r'pf(?:am)?\d{5}', accession):
        return 'pfam', 'PF' + accession[-5:]
    if re.fullmatch(r'(?:sm|smart)\d{5}', accession):
        return 'smart', 'SM' + accession[-5:]
    if re.fullmatch(r'cd\d{5}', accession):
        return 'cdd', accession
    return '', ''


def fetch_panel(path):
    panel = read_rows(path, FIELDS[:5])
    if not panel or len(panel) != len({row['reference_id'] for row in panel}):
        raise ValueError('Supply a nonempty reference panel with unique public accessions')
    observations = []
    for row in panel:
        identifier = row['reference_id'].strip().upper()
        if not re.fullmatch(r'[A-Z0-9]{6,10}(?:-\d+)?', identifier):
            raise ValueError(f'Invalid public UniProt accession: {identifier}')
        print(f'Architecture references: retrieving InterPro annotations for {identifier}', flush=True)
        record = f'https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{identifier}/?page_size=100'
        url = record
        seen = set()
        count = len(observations)
        while url:
            location = urlparse(url)
            if (location.scheme != 'https' or location.hostname != 'www.ebi.ac.uk'
                    or not location.path.startswith('/interpro/api/') or url in seen):
                raise ValueError(f'Unexpected InterPro page URL for {identifier}')
            seen.add(url)
            try:
                request = Request(url, headers={'Accept': 'application/json', 'User-Agent': 'AdhesomeWorkflow/1.0'})
                with urlopen(request, timeout=50) as response:
                    if response.status == 204:
                        break
                    data = json.load(response)
                    release = response.headers.get('InterPro-Version', '')
                    minor = response.headers.get('InterPro-Version-Minor', '')
                    version = f'{release}.{minor}' if release and minor else release or 'not_reported'
            except (URLError, TimeoutError, ValueError) as exc:
                raise ValueError(f'Cannot retrieve InterPro architecture for {identifier}: {exc}. Use --reference-architectures for an offline snapshot.') from exc
            for entry in data['results']:
                metadata = entry['metadata']
                source, accession = model(metadata['accession'])
                if (source not in PROVIDERS or metadata['source_database'].casefold() != source
                        or str(metadata.get('type', '')).casefold() in {'homologous_superfamily', 'site', 'conserved_site'}):
                    continue
                for protein in entry.get('proteins', ()):
                    if protein['accession'].upper() != identifier:
                        continue
                    for hit in protein.get('entry_protein_locations') or ():
                        fragments = hit.get('fragments') or ()
                        if not fragments:
                            continue
                        observations.append({**{field: row[field] for field in FIELDS[:5]},
                                             'source': source, 'domain_accession': accession,
                                             'domain_name': metadata.get('name', ''),
                                             'start': min(fragment['start'] for fragment in fragments),
                                             'end': max(fragment['end'] for fragment in fragments),
                                             'reference_length': protein['protein_length'],
                                             'record_url': record, 'release': version})
            url = data.get('next')
        if len(observations) == count:
            raise ValueError(f'No Pfam/CDD/SMART locations were returned for reference {identifier}')
    return observations


@dataclass(frozen=True, order=True)
class Hit:
    start: int
    end: int
    accession: str


def footprint(hits):
    """Collapse overlapping occurrences of the same accession, keeping repeats."""
    merged = defaultdict(list)
    for hit in sorted(set(hits)):
        same = merged[hit.accession]
        if not any(min(hit.end, old.end) - max(hit.start, old.start) + 1
                   >= 0.5 * min(hit.end - hit.start + 1, old.end - old.start + 1) for old in same):
            same.append(hit)
    return tuple(sorted(hit for group in merged.values() for hit in group))


def reference_profiles(rows):
    metadata, profiles = {}, defaultdict(lambda: defaultdict(list))
    unique = set()
    for row in rows:
        rid = row['reference_id'].strip()
        info = {key: row[key].strip() for key in FIELDS[1:5]}
        source, accession = model(row['domain_accession'])
        start, end, length = (int(row[field]) for field in ('start', 'end', 'reference_length'))
        if (not rid or not all(info.values()) or info['role'] not in {'assignment', 'comparison'}
                or source != row['source'].casefold() or not accession or not 1 <= start <= end <= length
                or not row['record_url'].startswith('https://') or not info['literature_url'].startswith('https://')):
            raise ValueError(f'Invalid reference annotation for {rid!r}: {row}')
        info['length'] = length
        if metadata.setdefault(rid, info) != info:
            raise ValueError(f'Conflicting reference labels or lengths for {rid}')
        hit = Hit(start, end, accession)
        profiles[rid][source].append(hit)
        unique.add((rid, source, hit))
    if not unique:
        raise ValueError('The architecture reference snapshot is empty')
    return [(rid, metadata[rid], {db: footprint(hits) for db, hits in sources.items()})
            for rid, sources in sorted(profiles.items())]


def target_hits(audit, selected_cdd, supplemental):
    observations = defaultdict(lambda: defaultdict(list))
    for row in audit:
        key = row['Specie'], row['protein_id']
        for field in ('Pfam_architecture', 'NCBI_CDD_architecture'):
            for hit in HIT.finditer(observed_text(row[field])):
                source, accession = model(hit[1])
                start, end = int(hit[2]), int(hit[3])
                if source and 1 <= start <= end <= row['length']:
                    observations[key][source].append(Hit(start, end, accession))
    targets = {(row['Specie'], row['protein_id']): row['length'] for row in audit}
    by_protein = defaultdict(list)
    for key in targets:
        by_protein[key[1]].append(key)
    for row in selected_cdd:
        keys = by_protein.get(row['sequence_id'], ())
        if len(keys) > 1:
            raise ValueError('CDD worksheet contains protein IDs shared across species. Supply species-keyed target hits as TSV.')
        if keys:
            add_target_hit(observations, targets, keys[0], row['accession'], row['start'], row['end'])
    for row in supplemental:
        key = row['Specie'], row['protein_id']
        if key not in targets:
            raise ValueError(f'Supplemental target domain hit has no Stage 2 protein: {key}')
        add_target_hit(observations, targets, key, row['accession'], row['start'], row['end'])
    return {key: {db: footprint(hits) for db, hits in sources.items() if hits}
            for key, sources in observations.items()}


def add_target_hit(observations, lengths, key, accession, start, end):
    source, accession = model(str(accession))
    if not source:
        return  # CDD cl superfamilies and imports other than Pfam/SMART are review context.
    start, end = int(start), int(end)
    if 1 <= start <= end <= lengths[key]:
        observations[key][source].append(Hit(start, end, accession))


def ordered_matches(query, reference):
    steps = [[0] * (len(reference) + 1) for _ in range(len(query) + 1)]
    for i, a in enumerate(query, 1):
        for j, b in enumerate(reference, 1):
            steps[i][j] = (steps[i-1][j-1] + 1 if a.accession == b.accession
                           else max(steps[i-1][j], steps[i][j-1]))
    pairs = []
    i, j = len(query), len(reference)
    while i and j:
        a, b = query[i-1], reference[j-1]
        if a.accession == b.accession:
            pairs.append((a, b))
            i, j = i-1, j-1
        elif steps[i-1][j] >= steps[i][j-1]:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def comparison(query, references):
    evidence = {}
    diagnostic = False
    for source in sorted(query.keys() & references.keys()):
        pairs = ordered_matches(query[source], references[source])
        qcov = len(pairs) / len(query[source])
        rcov = len(pairs) / len(references[source])
        evidence[source] = {'query_coverage': round(qcov, 3), 'reference_coverage': round(rcov, 3),
                            'score': 2 * len(pairs) / (len(query[source]) + len(references[source])),
                            'ordered_matches': [[a.accession, a.start, a.end, b.start, b.end] for a, b in pairs]}
        diagnostic |= min(qcov, rcov) >= MIN_COVERAGE and any(
            a.accession != x.accession and a.end < x.start and b.end < y.start
            for k, (a, b) in enumerate(pairs) for x, y in pairs[k+1:])
    score = sum(item['score'] for item in evidence.values()) / len(evidence) if evidence else 0
    return score, diagnostic, evidence


def review(query, profiles, canonical, stage2_family):
    by_family = {}
    comparable = False
    for rid, meta, reference in profiles:
        comparable |= bool(query.keys() & reference.keys())
        score, multiple_loci, evidence = comparison(query, reference)
        key = canonical(meta['family'])
        candidate = score, multiple_loci, rid, meta, evidence
        if score > 0 and (key not in by_family or candidate[:2] > by_family[key][:2]):
            by_family[key] = candidate
    ranking = sorted(by_family.values(), key=lambda row: (-row[0], row[2]))
    result = {'reference_architecture_status': 'no_matching_reference' if comparable else 'no_comparable_database_hits',
              'reference_architecture_family': '', 'reference_architecture_id': '', 'reference_architecture_score': '',
              'reference_competing_family': '', 'reference_family_margin': '', 'reference_literature_url': '',
              'reference_architecture_evidence': '', 'reference_protein_name': ''}
    if not ranking:
        return result
    score, multiple_loci, rid, meta, evidence = ranking[0]
    competitor = ranking[1] if len(ranking) > 1 else None
    margin = score - competitor[0] if competitor else None
    status = 'partial_reference_match'
    if score >= MIN_SCORE and multiple_loci:
        if margin is not None and margin < MIN_MARGIN:
            status = 'competing_reference_architectures'
        elif meta['role'] == 'comparison':
            status = 'comparison_family_match'
        elif competitor or canonical(meta['family']) == stage2_family:
            status = 'reference_supported'
        else:
            status = 'reference_match_without_comparator'
    result.update(reference_architecture_status=status, reference_architecture_family=meta['family'],
                  reference_architecture_id=rid, reference_architecture_score=round(score, 3),
                  reference_competing_family=competitor[3]['family'] if competitor else '',
                  reference_family_margin=round(margin, 3) if margin is not None else '',
                  reference_literature_url=meta['literature_url'], reference_protein_name=meta['putative_protein_name'],
                  reference_architecture_evidence=json.dumps(evidence, separators=(',', ':')))
    return result
