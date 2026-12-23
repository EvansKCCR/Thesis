"""Reconcile current candidate identities to portable family definitions and OGs."""
import csv
import json
import re
from collections import defaultdict, Counter
from pathlib import Path


def family_key(value):
    return re.sub(r'[^a-z0-9]+', '', str(value or '').casefold().replace('α', 'alpha').replace('β', 'beta'))


def alias_index(defaults, aliases):
    """Exact normalized names and reviewed aliases; ambiguous aliases abstain."""
    names = defaultdict(set)
    for family in defaults:
        names[family_key(family)].add(family)
    for name, target in aliases.items():
        targets = [target] if isinstance(target, str) else target
        for target in targets:
            matching = {target} if target in defaults else {family for family in defaults if family_key(family) == family_key(target)}
            names[family_key(name)].update(matching)
    return names


def resolve_family(row, names):
    # Prefer the most specific reviewed identity. Do not borrow a default
    # from a competing family or a more specific paralog of an umbrella.
    for term in (row.get('putative_audited_family'), row.get('architecture_subfamily'),
                 row.get('architecture_family_umbrella')):
        if not term:
            continue
        candidates = names.get(family_key(term), set())
        if candidates:
            return next(iter(candidates)) if len(candidates) == 1 else ''
    return ''


def load_portable_aliases(config):
    config = Path(config)
    explicit = json.loads((config/'post_analysis/portable_family_aliases.json').read_text(encoding='utf-8-sig'))
    if explicit['schema_version'] != '1.0':
        raise ValueError('Unsupported portable family alias schema')
    aliases = {key: [value] for key, value in explicit['aliases'].items()}
    # Existing identity rules provide authoritative family/name correspondences.
    # Keep competing names together so ambiguous aliases cannot choose a family.
    identity = json.loads((config/'annotation/family_identity_rules.json').read_text(encoding='utf-8-sig'))
    profiles = json.loads((config/'annotation/architecture_family_profiles.json').read_text(encoding='utf-8-sig'))
    for rule in [*identity['rules'], *profiles['profiles']]:
        family, name = rule.get('family'), rule.get('protein_name') or rule.get('name')
        if family and name and family not in explicit['aliases']:
            aliases.setdefault(family, []).append(name)
    return aliases


def orthogroup_ids(value):
    return {part.strip() for part in re.split(r'[;,|]', str(value or ''))
            if re.fullmatch(r'OG\d+', part.strip())}


def candidate_report(path):
    path = Path(path)
    if path.is_dir():
        path = path/'candidates/candidate_report.tsv' if (path/'candidates/candidate_report.tsv').is_file() else path/'candidate_report.tsv'
    if not path.is_file():
        raise ValueError('Current orthology candidate report is missing: '+str(path))
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not {'candidate_id', 'Orthogroup'} <= set(reader.fieldnames or ()):
            raise ValueError('Current orthology report requires candidate_id and Orthogroup columns')
        rows = list(reader)
    return path, rows


def audit_candidate_report(source, override=None):
    if override:
        return candidate_report(override)
    if source.suffix.lower() == '.xlsx':
        from openpyxl import load_workbook
        book = load_workbook(source, read_only=True, data_only=True)
        try:
            if 'Orthology_candidate_report' in book.sheetnames:
                stream = iter(book['Orthology_candidate_report'].values)
                fields = next(stream, ())
                if {'candidate_id','Orthogroup'} <= set(fields):
                    records = [dict(zip(fields, values)) for values in stream if any(values)]
                    if records:
                        return source, records
        finally:
            book.close()
    return None, None


def reconcile_orthogroups(rows, report=None):
    """Check current audit membership against the current candidate report when supplied."""
    mapping = {}
    if report is not None:
        for item in report:
            pid = str(item.get('candidate_id') or '')
            if not pid or pid in mapping:
                raise ValueError('Duplicate or missing current orthology candidate ID: '+str(pid))
            mapping[pid] = orthogroup_ids(item.get('Orthogroup'))
    for row in rows:
        pid = row['protein_id']
        current = orthogroup_ids(row.get('Orthology_Orthogroup'))
        row.setdefault('original_orthogroup_assignment', row.get('Orthology_Orthogroup',''))
        if report is not None:
            new = mapping.get(pid, set())
            if current and current != new:
                raise ValueError('Current audit and orthology report disagree for '+pid)
            current = new
        row['Orthology_Orthogroup'] = next(iter(current)) if len(current) == 1 else ''
        row['orthogroup_reconciliation_status'] = (
            'current_report_verified' if len(current) == 1 and report is not None else
            'current_audit_membership' if len(current) == 1 else
            'ambiguous_current_orthogroups' if current else 'unassigned')
    return rows


def select_species(rows, requested, aliases):
    if not requested:
        return rows
    available = {row['Specie'] for row in rows}
    wanted = {name if name in available else aliases.get(name, name) for name in requested}
    unknown = wanted - available
    if unknown:
        raise ValueError('Requested species absent from candidate library: '+', '.join(sorted(unknown)))
    return [row for row in rows if row['Specie'] in wanted]


def annotate_workflow_modules(rows, config, aliases):
    """Retain the current rule-defined module when no curated tier exists."""
    rules = json.loads((Path(config)/'annotation/family_rules.json').read_text(encoding='utf-8-sig'))['families']
    reverse = defaultdict(set)
    for family, rule in rules.items():
        if rule.get('module') and rule.get('classification_level') in ('family','subfamily'):
            reverse[family_key(family)].add(rule['module'])
            for name in aliases.get(family,()):
                reverse[family_key(name)].add(rule['module'])
    for row in rows:
        modules = reverse.get(family_key(row['putative_audited_family']),set())
        if (row.get('Classification_replay_status')!='SOURCE_NEGATIVE_EXCLUDED'
                and row.get('final_annotation_scope') in ('specific_family','broad_family','divergent_family')
                and len(modules)==1):
            row['Current_workflow_module']=next(iter(modules))
            row['Current_workflow_module_basis']='Current architecture-supported family and configured family module'
        else:
            row['Current_workflow_module']=''
            row['Current_workflow_module_basis']=''
    return rows


def annotate_cohort(rows):
    """Summarize family membership in each current species and orthogroup."""
    groups = defaultdict(Counter)
    for row in rows:
        og = row.get('Orthology_Orthogroup')
        family = row.get('Reference_family_for_tier') or row.get('putative_audited_family')
        if (og and family and family.casefold() not in ('unassigned','unresolved','none','n/a')
                and row.get('Classification_replay_status') != 'SOURCE_NEGATIVE_EXCLUDED'):
            groups[row['Specie'], og][family] += 1
    for row in rows:
        counts = groups.get((row['Specie'], row.get('Orthology_Orthogroup')), {})
        row['current_species_orthogroup_family_counts'] = json.dumps(dict(counts), ensure_ascii=False, sort_keys=True)
        row['current_species_orthogroup_family_status'] = ('mixed_family_membership' if len(counts) > 1 else
                                                         'one_observed_family' if counts else 'unassigned')
    return rows
