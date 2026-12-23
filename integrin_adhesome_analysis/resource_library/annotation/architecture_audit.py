"""Standalone final annotation review for a saved Stage 2 family audit."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
import tempfile

from pipeline_paths import CONFIG, VALIDATION


REQUIRED = ('Specie', 'protein_id', 'putative_audited_family', 'grade', 'length')
DEFAULT_RULES = CONFIG / 'annotation/architecture_audit_rules.json'
DEFAULT_REFERENCE_PANEL = CONFIG / 'annotation/architecture_reference_panel.tsv'
DEFAULT_REFERENCE_SNAPSHOT = CONFIG / 'annotation/architecture_reference_snapshot.tsv'
DEFAULT_COMPARTMENT_INVENTORY = CONFIG / 'annotation/compartment_family_inventory.csv'
DEFAULT_INVENTORY_POLICY = CONFIG / 'annotation/architecture_inventory_policy.json'
FAMILY_RULES = CONFIG / 'annotation/family_rules.json'
IDENTITY_RULES = CONFIG / 'annotation/family_identity_rules.json'
STAGE2_EVIDENCE = CONFIG / 'annotation/stage2_evidence_rules.json'
FINAL_NAMING = CONFIG / 'annotation/architecture_final_naming.json'
FAMILY_PROFILES = CONFIG / 'annotation/architecture_family_profiles.json'
CDD_REFERENCE_PROFILES = CONFIG / 'annotation/architecture_cdd_reference_profiles.json'
UMBRELLA_RULES = CONFIG / 'annotation/architecture_umbrella_rules.json'
ARCHITECTURE_CATALOGUE = CONFIG / 'annotation/protein_family_architecture.tsv'
POSITIVE_CONTROL_PROFILE_METADATA = CONFIG / 'annotation/architecture_positive_control_reference_metadata.json'
ANNOTATION_COLUMNS = (
    'Specie', 'protein_id', 'Orthology_Orthogroup', 'length', 'grade', 'putative_audited_family',
    'final_audited_family', 'final_protein_name', 'final_annotation_scope', 'architecture_match',
    'architecture_match_basis', 'architecture_profile_confidence_label',
    'architecture_catalogue_profile_status', 'architecture_catalogue_profile_count',
    'architecture_catalogue_profile_reference_ids',
    'architecture_family_umbrella', 'architecture_subfamily',
    'consolidated_architecture',
)


def add_command(subparsers):
    command = subparsers.add_parser('architecture-audit', help='Review saved Stage 2 annotations and benchmark calibrator homologue recovery')
    command.add_argument('--input', type=Path, required=True, help='Stage 2 XLSX, CSV, TSV, or directory containing Stage_2_output.xlsx')
    command.add_argument('--sheet', default='Audited_family_assignment')
    command.add_argument('--out', type=Path, required=True, help='New architecture audit directory')
    command.add_argument('--assessment-mode', choices=('references', 'legacy-rules'), default='references',
                         help='Evaluate architecture rules in both modes. Reference mode also compares reference architectures')
    command.add_argument('--rules', type=Path, default=DEFAULT_RULES, help='Domain equivalences and optional legacy family rules')
    command.add_argument('--compartment-family-inventory', type=Path,
                         help='Optional reviewed inventory for these exact orthogroups; default reconciles the current cohort')
    command.add_argument('--orthology', type=Path, help='Current candidate_report.tsv or orthology results directory')
    command.add_argument('--inventory-policy', type=Path, default=DEFAULT_INVENTORY_POLICY,
                         help='Divergent architecture support thresholds and non-promotion safeguards')
    references = command.add_mutually_exclusive_group()
    references.add_argument('--reference-architectures', type=Path, help='Use a saved accession-and-coordinate reference TSV or CSV')
    references.add_argument('--fetch-interpro', action='store_true', help='Refresh selected public references from InterPro')
    command.add_argument('--reference-panel', type=Path, help='Literature-linked reference accessions for --fetch-interpro')
    command.add_argument('--reference-sources', choices=('pfam', 'cdd', 'smart'), nargs='+',
                         help='Restrict architecture comparisons to selected member databases')
    command.add_argument('--target-domain-hits', type=Path, help='Optional additional observed target hits with species, protein IDs, accessions and coordinates')
    command.add_argument('--protein-fasta', type=Path, action='append', default=[],
                         help='Optional target FASTA to check sequence integrity. Repeat for additional files.')
    command.add_argument('--skip-cdd-worksheet', action='store_true', help='Use target hit TSV instead of joining the selected CDD worksheet')
    command.add_argument('--homology-run', type=Path, help='Completed assess_species_calibrator_recovery.py output with matching target species')
    command.add_argument('--labels', type=Path, default=VALIDATION / 'calibration_set.xlsx')
    command.add_argument('--calibrators', type=Path, default=VALIDATION / 'calibration.faa')
    command.set_defaults(func=run)


def data_rows(path, sheet):
    if path.suffix.lower() == '.xlsx':
        from openpyxl import load_workbook

        workbook = load_workbook(path, read_only=True, data_only=True)
        try:
            yield from workbook[sheet].values
        finally:
            workbook.close()
    elif path.suffix.lower() in ('.csv', '.tsv'):
        csv.field_size_limit(16 * 1024 * 1024)
        with path.open('r', encoding='utf-8-sig', newline='') as handle:
            yield from csv.reader(handle, delimiter='\t' if path.suffix.lower() == '.tsv' else ',')
    else:
        raise ValueError('Architecture audit input must be XLSX, CSV or TSV')


def read_audit(path, sheet):
    stream = data_rows(path, sheet)
    rows, seen = [], set()
    try:
        headers = [str(cell or '').strip() for cell in next(stream, ())]
        if len(headers) != len(set(headers)) or set(REQUIRED) - set(headers):
            raise ValueError('Stage 2 input requires unique headers and columns: ' + ', '.join(REQUIRED))
        for line, values in enumerate(stream, 2):
            if not any(cell is not None and cell != '' for cell in values):
                continue
            if len(values) != len(headers):
                raise ValueError(f'Stage 2 input row {line} has a different column count from its header')
            row = dict(zip(headers, values))
            for field in (*REQUIRED, 'Pfam_architecture', 'NCBI_CDD_architecture', 'protein_name', 'Orthology_Orthogroup', 'family_decision'):
                value = row.get(field)
                row[field] = str(value if value is not None else '').strip()
            key = row['Specie'], row['protein_id']
            if not all(key) or key in seen or row['grade'] not in ('A', 'B', 'C', 'D'):
                raise ValueError(f'Invalid or duplicate Stage 2 species/protein/grade on row {line}: {key}')
            if row['Orthology_Orthogroup'].casefold() in {'none', 'na', 'n/a', 'unassigned', 'not_tested', '-'}:
                row['Orthology_Orthogroup'] = ''
            try:
                length = float(row['length'])
                if not length.is_integer() or length < 1:
                    raise ValueError
                row['length'] = int(length)
            except ValueError as exc:
                raise ValueError(f'Invalid Stage 2 protein length on row {line}: {key}') from exc
            seen.add(key)
            rows.append(row)
    finally:
        stream.close()
    if not rows:
        raise ValueError('Stage 2 audit contains no protein records')
    return rows


def write_table(path, rows, fields=()):
    fields = list(dict.fromkeys([*fields, *(key for row in rows for key in row)]))
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def selected_cdd(path):
    from openpyxl import load_workbook

    book = load_workbook(path, read_only=True, data_only=True)
    try:
        if 'NCBI_CDD_selected_hits' not in book.sheetnames:
            return []
        stream = iter(book['NCBI_CDD_selected_hits'].values)
        columns = tuple(next(stream, ()))
        required = ('sequence_id', 'accession', 'start', 'end')
        if not columns:
            return []
        if columns == ('evidence_status',):
            # The audit report deliberately represents an empty evidence type
            # with this single status row instead of an empty worksheet.
            if all(values == ('No records supplied for this evidence type',)
                   or not any(values) for values in stream):
                return []
            raise ValueError('Unexpected CDD evidence status worksheet')
        if not set(required) <= set(columns):
            if not any(any(value is not None and value != '' for value in values) for values in stream):
                return []  # An empty optional evidence sheet may have had its columns compacted.
            raise ValueError('The NCBI_CDD_selected_hits sheet lacks the accession or coordinate columns')
        evidence = ('short_name', 'hit_type', 'hit_category', 'incomplete', 'interpretation', 'evalue', 'bitscore',
                    'specific_bitscore_cutoff', 'specific_evalue_cutoff', 'specific_threshold_met', 'model_coverage')
        offsets = {field: columns.index(field) for field in (*required, *evidence) if field in columns}
        return [{field: values[i] for field, i in offsets.items()} for values in stream
                if values[offsets['sequence_id']]]
    finally:
        book.close()


def review_references(args, rows, observations, supported, naming, embedded_hits, supplemental, cdd_index):
    from architecture_references import (FIELDS, PROVIDERS, fetch_panel, read_rows, reference_profiles, review,
                                          target_hits, MIN_COVERAGE, MIN_MARGIN, MIN_SCORE)

    if args.reference_panel and not args.fetch_interpro:
        raise ValueError('--reference-panel requires --fetch-interpro')
    path = ((args.reference_panel or DEFAULT_REFERENCE_PANEL) if args.fetch_interpro
            else (args.reference_architectures or DEFAULT_REFERENCE_SNAPSHOT))
    sources = set(args.reference_sources or PROVIDERS)
    reference_rows = fetch_panel(path) if args.fetch_interpro else read_rows(path, FIELDS)
    reference_rows = [row for row in reference_rows if row['source'].casefold() in sources]
    naming.set_literature_families(reference_rows)
    profiles = reference_profiles(reference_rows)
    unknown = {info['family'] for _, info, _ in profiles if info['role'] == 'assignment'} - supported
    if unknown:
        raise ValueError(f'Unregistered assignment families in reference panel: {sorted(unknown)}')
    observed = target_hits(rows, embedded_hits, supplemental)
    print(f'Architecture audit: comparing {len(rows)} proteins with {len(profiles)} public references', flush=True)
    final = []
    for row, architecture in zip(rows, observations):
        key = row['Specie'], row['protein_id']
        reference = review(observed.get(key, {}), profiles, naming.canonical,
                           naming.canonical(row['putative_audited_family']))
        final.append(naming.adjudicate(row, architecture, reference, cdd_index.get(key, ())))
    metadata = {'reference_proteins': len(profiles), 'reference_locations': len(reference_rows),
                'source_databases': sorted({row['source'] for row in reference_rows}),
                'reference_releases': sorted({row['release'] for row in reference_rows}),
                'scoring': {'min_architecture_score': MIN_SCORE, 'min_each_coverage': MIN_COVERAGE,
                            'min_family_margin': MIN_MARGIN},
                'statuses': dict(Counter(row['reference_architecture_status'] for row in final))}
    inputs = [path, Path(__file__).with_name('architecture_references.py')]
    return final, reference_rows, metadata, inputs


def run(args):
    from annotate_orthogroups_calibrators import digest
    from architecture_assessment import HIT, assess
    from architecture_benchmark import benchmark, read_json
    from architecture_checklist import TEMPLATE, checklist, read_sequence_evidence
    from architecture_cdd_resolution import structured_cdd_rows
    from architecture_family_profiles import annotate_family_profiles, reference_match
    from architecture_inventory import apply_inventory_architecture_context, apply_reviewed_variants
    from architecture_naming import NamingPolicy, apply_orthogroup_context
    from architecture_references import read_rows
    from architecture_umbrellas import annotate_umbrellas

    source = args.input / 'Stage_2_output.xlsx' if args.input.is_dir() else args.input
    out = args.out.resolve()
    if out.exists() or out == source.resolve():
        raise ValueError(f'Choose a new architecture audit output directory: {out}')
    print(f'Architecture audit: reading {source}', flush=True)
    source_hash = digest(source)
    rows = read_audit(source, args.sheet)
    from resource_library.post_analysis.family_reconciliation import audit_candidate_report, reconcile_orthogroups
    report_path, report = audit_candidate_report(source, getattr(args, 'orthology', None))
    reconcile_orthogroups(rows, report)
    rules = read_json(args.rules)
    families = read_json(FAMILY_RULES)
    if rules['schema_version'] != '1.0' or not rules['rules']:
        raise ValueError('Architecture audit requires a nonempty 1.0 rule catalogue')
    identity = read_json(IDENTITY_RULES)['rules']
    overlays = read_json(STAGE2_EVIDENCE)['family_rules']
    supported = set(families['families']) | {r['family'] for r in identity}
    unknown = {r['workflow_family'] for r in rules['rules'] if r.get('workflow_family')} - supported
    if unknown:
        raise ValueError(f'Unknown canonical workflow families in architecture rules: {sorted(unknown)}')
    aliases = {key.casefold(): value.casefold() for key, value in families.get('canonical_family_aliases', {}).items()
               if isinstance(value, str)}

    def canonical(value):
        key = value.strip().casefold()
        if key in {'', 'unassigned', 'unresolved', 'none', 'n/a'}:
            return ''
        return aliases.get(key, key)

    naming_config = read_json(FINAL_NAMING)
    naming = NamingPolicy(naming_config, [*identity, *overlays], canonical)

    use_rules = args.assessment_mode == 'legacy-rules'
    if use_rules and any((args.reference_architectures, args.fetch_interpro, args.reference_panel,
                          args.reference_sources)):
        raise ValueError('Reference options require --assessment-mode references')
    embedded_hits = (selected_cdd(source) if source.suffix.lower() == '.xlsx' and not args.skip_cdd_worksheet else [])
    supplemental = (read_rows(args.target_domain_hits, ('Specie', 'protein_id', 'accession', 'start', 'end'))
                    if args.target_domain_hits else [])
    cdd_index = structured_cdd_rows(rows, embedded_hits, supplemental)
    print(f'Architecture audit: consolidating observed domains for {len(rows)} proteins', flush=True)
    observations, subgroups = assess(rows, rules)
    inventory_policy = read_json(args.inventory_policy)
    observations, inventory_architectures, inventory_metadata = apply_inventory_architecture_context(
        rows, observations, args.compartment_family_inventory, inventory_policy, rules.get('domain_groups', {}))
    inputs = [args.rules, FAMILY_RULES, IDENTITY_RULES, STAGE2_EVIDENCE, FINAL_NAMING, Path(__file__), *(
        Path(__file__).with_name(name) for name in ('architecture_assessment.py', 'architecture_benchmark.py',
                                                  'architecture_naming.py', 'architecture_cdd_resolution.py',
                                                  'architecture_inventory.py')),
        args.inventory_policy, FAMILY_PROFILES, CDD_REFERENCE_PROFILES,
        Path(__file__).with_name('architecture_family_profiles.py'), UMBRELLA_RULES, ARCHITECTURE_CATALOGUE,
        POSITIVE_CONTROL_PROFILE_METADATA,
        Path(__file__).with_name('architecture_umbrellas.py'), Path(__file__).with_name('architecture_checklist.py'),
        *args.protein_fasta]
    if args.compartment_family_inventory is not None:
        inputs.append(args.compartment_family_inventory)
    if report_path:
        inputs.append(report_path)
    if use_rules:
        inputs.append(DEFAULT_REFERENCE_PANEL)
    if args.target_domain_hits:
        inputs.append(args.target_domain_hits)
    reference_rows, reference_metadata = [], None
    if use_rules:
        naming.set_literature_families(read_rows(DEFAULT_REFERENCE_PANEL, ('reference_id', 'family',
            'putative_protein_name', 'role', 'literature_url')))
        final = [naming.adjudicate(row, evidence, cdd_records=cdd_index.get((row['Specie'], row['protein_id']), ()))
                 for row, evidence in zip(rows, observations)]
    else:
        final, reference_rows, reference_metadata, reference_inputs = review_references(
            args, rows, observations, supported, naming, embedded_hits, supplemental, cdd_index)
        inputs.extend(reference_inputs)
    apply_reviewed_variants(final, args.compartment_family_inventory, inventory_policy, canonical)
    final = apply_orthogroup_context(final, naming_config, rules.get('domain_groups', {}), canonical)
    cdd_reference_profiles = read_json(CDD_REFERENCE_PROFILES)
    annotate_family_profiles(final, args.compartment_family_inventory, read_json(FAMILY_PROFILES), canonical,
                             cdd_index, cdd_reference_profiles)
    control_profile_metadata = read_json(POSITIVE_CONTROL_PROFILE_METADATA)
    umbrella_summary = annotate_umbrellas(final, ARCHITECTURE_CATALOGUE, read_json(UMBRELLA_RULES),
                                          rules, cdd_index, canonical)
    if args.compartment_family_inventory is None:
        # OrthoFinder group numbers are local to a run. Portable profiles and
        # independently reviewed members of the current groups establish context.
        final = apply_orthogroup_context(final, naming_config, rules.get('domain_groups', {}), canonical)
        reviewed_labels = {i: {key: row[key] for key in ('architecture_variant_annotation','architecture_variant_relation','architecture_variant_domains','architecture_divergence_provenance','architecture_variant_status') if key in row}
                           for i,row in enumerate(final) if row.get('architecture_reviewed_variant_status') == 'assigned'}
        final, inventory_architectures, inventory_metadata = apply_inventory_architecture_context(
            final, final, None, inventory_policy, rules.get('domain_groups', {}), cohort_inventory=True)
        for i, values in reviewed_labels.items():
            final[i].update(values)
        for row in final:
            if row.get('architecture_context_status') in {'orthogroup_divergent_family_candidate', 'orthogroup_supported_fusion_domain', 'orthogroup_supported_fragment_candidate'}:
                row['architecture_match'], row['architecture_match_basis'] = reference_match(row)
    sequence_evidence = read_sequence_evidence(args.protein_fasta, final)
    checklist_rows = checklist(final, sequence_evidence, bool(args.protein_fasta), rules, cdd_index, canonical)
    inventory_variant_labels = {}
    for row in final:
        if row['architecture_context_status'] in {'reviewed_inventory_variant', 'orthogroup_supported_fusion_domain',
                                                  'orthogroup_divergent_family_candidate'}:
            signature = ';'.join(match.group(1) for match in HIT.finditer(row['consolidated_architecture']))
            key = row['Orthology_Orthogroup'], signature
            inventory_variant_labels.setdefault(key, set()).add(row['architecture_context_family_label'])
    for entry in inventory_architectures:
        key = entry['orthogroup'], entry['architecture_signature']
        entry['assigned_variant_labels'] = ';'.join(sorted(inventory_variant_labels.get(key, ())))
    inventory_metadata['reviewed_variant_status_counts'] = dict(
        Counter(row['architecture_reviewed_variant_status'] for row in final))
    reviewed_profiles = defaultdict(list)
    for row in final:
        status = row['architecture_reviewed_variant_status']
        if status != 'no_reviewed_variant_for_group':
            key = (row['Orthology_Orthogroup'], row['architecture_reviewed_variant_rule'], status)
            reviewed_profiles[key].append(row)
    profile_rows = []
    for (orthogroup, rule, status), members in sorted(reviewed_profiles.items()):
        counts = Counter(row['Specie'] for row in members)
        profile_rows.append(dict(orthogroup=orthogroup, reviewed_rule=rule, status=status,
                                 candidate_count=len(members), species_count=len(counts),
                                 one_candidate_per_represented_species=all(count == 1 for count in counts.values()),
                                 per_species_counts=json.dumps(dict(counts), sort_keys=True),
                                 member_ids=';'.join(sorted(row['protein_id'] for row in members))))
    rates, links, thresholds = [], [], None
    if args.homology_run:
        index = {(row['Specie'], row['protein_id']): row for row in final}
        rates, links, benchmark_inputs, thresholds = benchmark(args.homology_run, args.labels,
                                                               args.calibrators, index, canonical)
        inputs.extend(benchmark_inputs)
        if reference_metadata:
            from annotate_orthogroups_calibrators import table

            control_ids = {str(row.get('accession') or '').upper() for row in table(args.labels)}
            reference_metadata['reference_accessions_in_calibration_labels'] = sorted(
                control_ids & {row['reference_id'].upper() for row in reference_rows})
    if digest(source) != source_hash:
        raise ValueError('Stage 2 input changed during the architecture audit')
    receipt = {'version': '1.0', 'status': 'complete', 'stage2_sheet': args.sheet if source.suffix.lower() == '.xlsx' else None,
               'architecture_assessment_mode': args.assessment_mode, 'architecture_references': reference_metadata,
               'compartment_family_inventory': inventory_metadata,
               'architecture_naming_policy': naming_config.get('naming_policy_version', naming_config['schema_version']),
               'architecture_rule_status': dict(Counter(row['architecture_rule_status'] for row in final)),
               'architecture_match': dict(Counter(row['architecture_match'] for row in final)),
               'architecture_family_profiles': dict(Counter(row['architecture_profile_status'] for row in final)),
               'architecture_family_profile_cdd_support': dict(Counter(
                   row.get('architecture_profile_cdd_status', 'not_recorded') for row in final)),
               'architecture_cdd_reference_profiles': {
                   'source': cdd_reference_profiles.get('source', {}),
                   'selection_policy': cdd_reference_profiles.get('selection_policy', {}),
                   'profile_count': len(cdd_reference_profiles.get('profiles', {})),
                   'matched_candidates': sum(bool(row.get('architecture_profile_cdd_models')) for row in final),
                   'tie_break_assignments': sum(row.get('architecture_profile_cdd_resolution') ==
                                                'unique_profile_competition_resolved' for row in final),
               },
               'architecture_catalogue': {**umbrella_summary,
                   'reviewed_positive_control_source': control_profile_metadata},
               'architecture_review_checklist': {
                   'template': TEMPLATE,
                   'dispositions': dict(Counter(row['decision'] for row in checklist_rows)),
                   'adhesome_relevance': dict(Counter(row['adhesome_relevance'] for row in checklist_rows)),
                   'assignments_by_route': dict(Counter(row['assignment_route'] for row in checklist_rows)),
               },
               'architecture_family_evidence_priority': dict(Counter(row['architecture_family_evidence_priority'] for row in final)),
               'architecture_orthogroup_context': dict(Counter(row['architecture_context_status'] for row in final)),
               'architecture_cdd_resolution': dict(Counter(row['architecture_cdd_status'] for row in final)),
               'final_annotation_scopes': dict(Counter(row['final_annotation_scope'] for row in final)),
               'final_assignment_roles': dict(Counter(row['final_assignment_role'] for row in final)),
               'reviewed_corrections': dict(Counter(row['architecture_naming_rule'] for row in final
                                                   if row['architecture_audit_decision'] == 'reviewed_architecture_correction')),
               'proteins': len(final), 'orthogroup_subgroups': len(subgroups),
               'decisions': dict(Counter(row['architecture_audit_decision'] for row in final)),
               'benchmark_scope': 'whole_gene_level_target_proteomes_after_QC' if rates else 'not_requested',
               'benchmark_thresholds': thresholds,
               'benchmark_pooled_positive_recovery': [row for row in rates if row['species'] == 'ANY_TARGET' and row['control_class'] == 'positive'],
               'inputs_sha256': {str(source.resolve()): source_hash, **{str(path.resolve()): digest(path) for path in inputs}}}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.architecture-audit-', dir=out.parent) as scratch:
        folder = Path(scratch) / 'results'
        folder.mkdir()
        write_table(folder / 'final_architecture_annotations.tsv',
                    [{key: row[key] for key in ANNOTATION_COLUMNS} for row in final], fields=ANNOTATION_COLUMNS)
        write_table(folder / 'architecture_review_checklist.tsv', checklist_rows)
        evidence_keys = ['Specie', 'protein_id']
        write_table(folder / 'architecture_audit_evidence.tsv', [
            {key: value for key, value in row.items() if key in evidence_keys or key not in ANNOTATION_COLUMNS}
            for row in final], fields=evidence_keys)
        if reference_rows:
            write_table(folder / 'architecture_reference_snapshot.tsv', reference_rows)
        write_table(folder / 'orthogroup_architecture_subgroups.tsv', subgroups, fields=(
            'orthogroup', 'architecture_subgroup', 'members', 'orthogroup_members', 'representative_species',
            'representative_protein_id', 'median_length', 'representative_architecture', 'family_proposals', 'member_ids'))
        write_table(folder / 'orthogroup_inventory_architecture_context.tsv', inventory_architectures, fields=(
            'orthogroup', 'architecture_subgroup', 'inventory_family_contexts', 'inventory_roles',
            'inventory_branches', 'inventory_tiers', 'inventory_source_rows', 'architecture_signature',
            'members', 'species', 'orthogroup_members_in_audit', 'dominant_architecture_subgroup',
            'dominant_architecture_signature', 'variant_relation', 'variant_status', 'variant_domains',
            'variant_annotation'))
        write_table(folder / 'reviewed_inventory_architecture_profiles.tsv', profile_rows, fields=(
            'orthogroup', 'reviewed_rule', 'status', 'candidate_count', 'species_count',
            'one_candidate_per_represented_species', 'per_species_counts', 'member_ids'))
        if rates:
            write_table(folder / 'calibration_homologue_recovery.tsv', rates)
            write_table(folder / 'calibration_homologue_details.tsv', links, fields=(
                'species', 'calibrator_id', 'protein_id', 'qualifying_forward', 'qualifying_reverse', 'unique_rbh',
                'target_length', 'control_role', 'control_class', 'calibration_protein_name', 'expected_families',
                'expected_broad_families', 'label_source', 'audit_join', 'stage2_grade', 'stage2_family', 'final_family',
                'stage2_agreement', 'final_agreement', 'final_decision', 'final_annotation_scope',
                'final_assignment_role', 'architecture_cdd_status', 'architecture_pfam_status',
                'architecture_pfam_architecture_candidates', 'architecture_family_evidence_priority', 'architecture_context_family_label',
                'architecture_context_status', 'architecture_context_feature_domains', 'architecture_review'))
        receipt['outputs_sha256'] = {path.name: digest(path) for path in sorted(folder.iterdir())}
        (folder / 'workflow_manifest.json').write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
        if out.exists():
            raise ValueError(f'Architecture audit output appeared during execution: {out}')
        folder.rename(out)
    print(f'Architecture audit complete: {out}', flush=True)
