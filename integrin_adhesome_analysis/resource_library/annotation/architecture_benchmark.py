"""Score target annotations against calibration homologues from saved proteome searches."""

from collections import Counter, defaultdict
import json
from pathlib import PurePosixPath

from annotate_orthogroups_calibrators import bind_labels, digest, fasta, table
from assess_species_calibrator_recovery import METHODS
from calibrate_identity import expected_broad_families, expected_family_resolution
from evaluate_validation import control_class


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def controls(labels_path, fasta_path, canonical):
    labels = bind_labels(fasta(fasta_path), table(labels_path))
    for label in labels.values():
        label['control_class'] = control_class(label['class'])
        resolution = expected_family_resolution(label) if label['control_role'] == 'positive' else {}
        exact = resolution.get('families', set()) - {'other_named_identity_outside_current_family_catalogue'}
        broad = expected_broad_families(label, exact) if exact else set()
        label['expected'] = {canonical(family) for family in exact}
        label['expected_broad'] = {canonical(family) for family in broad} - label['expected']
        label['label_source'] = resolution.get('family_label_source', '')
        if not label['control_class']:
            raise ValueError(f"Unsupported calibration class: {label['class']}")
    return labels


def search_inputs(directory, labels_path, fasta_path, labels, audit_species):
    contract = read_json(directory / 'contract.json')
    summary = read_json(directory / 'summary.json')
    species = contract['species']
    if (summary.get('scope') != 'whole_gene_level_target_proteomes_after_QC' or not species
            or len(set(species)) != len(species) or set(species) != summary['species_coverage'].keys()
            or set(species) != audit_species or 'ANY_TARGET' in species
            or any(not code.isalnum() and not code.replace('_', '').isalnum() for code in species)):
        raise ValueError('Provide a completed whole-proteome recovery run for exactly the Stage 2 species')
    for path in (labels_path, fasta_path):
        allowed = {checksum for source, checksum in contract['inputs'].items()
                   if PurePosixPath(source.replace('\\', '/')).name == path.name}
        if digest(path) not in allowed:
            raise ValueError(f'Calibration file differs from the saved homology search contract: {path}')
    if dict(Counter(label['control_role'] for label in labels.values())) != summary['controls']:
        raise ValueError('Calibration control counts differ from the saved homology summary')
    return contract, species


def flag(value):
    if value not in ('True', 'False'):
        raise ValueError(f'Expected True or False in cached homology evidence, got {value!r}')
    return value == 'True'


def species_links(folder, code, labels):
    paths = [folder / 'prepared/preparation.json', folder / f'prepared/{code}.faa',
             folder / 'rbh_status.tsv', folder / 'control_homologues.tsv']
    preparation, proteome, status_path, detail_path = paths
    if digest(proteome) != read_json(preparation)['output_sha256']:
        raise ValueError(f'{code}: prepared proteome does not match its receipt')
    lengths = {identifier: len(seq) for identifier, seq in fasta(proteome).items()}
    statuses = table(status_path)
    if (len(statuses) != len(labels) or {row['calibrator_id'] for row in statuses} != labels.keys()
            or any(row['control_role'] != labels[row['calibrator_id']]['control_role'] for row in statuses)):
        raise ValueError(f'{code}: cached RBH status must cover the full calibration panel exactly once')
    strict = {(row['calibrator_id'], row['forward_best_protein_id']) for row in statuses
              if row['rbh_status'] == 'reciprocal_unique'}
    seen = set()
    observed_strict = set()
    result = []
    for row in table(detail_path):
        control, protein = row['calibrator_id'], row['protein_id']
        key = control, protein
        if (control not in labels or protein not in lengths or key in seen
                or row['control_role'] != labels[control]['control_role']):
            raise ValueError(f'{code}: incompatible or duplicate saved homology pair {key}')
        first, reverse, reciprocal = (flag(row[field]) for field in
                                      ('qualifying_forward', 'qualifying_reverse', 'unique_rbh'))
        if not (first or reverse) or (reciprocal and not (first and reverse)):
            raise ValueError(f'{code}: inconsistent direction evidence for {key}')
        seen.add(key)
        if reciprocal:
            observed_strict.add(key)
        result.append(dict(species=code, calibrator_id=control, protein_id=protein,
                           qualifying_forward=first, qualifying_reverse=reverse, unique_rbh=reciprocal,
                           target_length=lengths[protein]))
    if observed_strict != strict:
        raise ValueError(f'{code}: unique RBH links disagree with the saved status table')
    return result, paths


def agreement(family, label, scope=''):
    if not family:
        return 'unassigned'
    if not label['expected']:
        return 'no_reference_family'
    if family in label['expected']:
        return 'compatible_broad_family' if scope == 'broad_family' else 'exact_family'
    if family in label['expected_broad']:
        return 'compatible_broad_family'
    return 'different_family'


def percent(numerator, denominator):
    return round(100 * numerator / denominator, 3) if denominator else None


def metrics(species, method, role, cohort, matches):
    homologous = set(matches)
    labelled = {key for key in cohort if cohort[key]['expected']}
    row = dict(species=species, matching_method=method, control_class=role,
               total_controls=len(cohort), controls_with_homologue=len(homologous),
               homologue_recovery_percent_all_controls=percent(len(homologous), len(cohort)),
               family_labelled_controls=len(labelled), homologous_family_labelled_controls=len(homologous & labelled))

    def recovered(predicate):
        return {key for key, links in matches.items() if any(predicate(link) for link in links)}

    present = recovered(lambda link: link['audit_join'] == 'matched')
    target_pairs = {(link['species'], link['protein_id']) for links in matches.values() for link in links}
    present_pairs = {(link['species'], link['protein_id']) for links in matches.values() for link in links
                     if link['audit_join'] == 'matched'}
    row.update(controls_in_stage2_output=len(present),
               output_recovery_percent_homologous_controls=percent(len(present), len(homologous)),
               output_recovery_percent_all_controls=percent(len(present), len(cohort)),
               unique_target_homologues=len(target_pairs), target_homologues_in_stage2_output=len(present_pairs),
               output_recovery_percent_target_homologues=percent(len(present_pairs), len(target_pairs)))
    for grade in 'ABCD':
        row[f'controls_with_grade_{grade}'] = len(recovered(lambda link: link['stage2_grade'] == grade))
    row['stage2_supported_AB_controls'] = len(recovered(lambda link: link['stage2_grade'] in ('A', 'B')
                                                       and link['stage2_family']))
    row['controls_with_new_architecture_assignment'] = len(recovered(
        lambda link: link['final_decision'] == 'architecture_supported_putative_family'))
    row['controls_with_reviewed_architecture_correction'] = len(recovered(
        lambda link: link['final_decision'] == 'reviewed_architecture_correction'))
    row['controls_with_cdd_specific_resolution'] = len(recovered(
        lambda link: link['final_decision'] == 'architecture_cdd_specific_resolution'))
    row['controls_with_orthogroup_fragment_candidate'] = len(recovered(
        lambda link: link.get('architecture_context_status') == 'orthogroup_supported_fragment_candidate'))
    row['controls_with_orthogroup_fusion_domain_label'] = len(recovered(
        lambda link: link.get('architecture_context_status') == 'orthogroup_supported_fusion_domain'))
    row['controls_with_divergent_family_candidate'] = len(recovered(
        lambda link: link.get('final_annotation_scope') == 'divergent_family'))
    row['controls_with_reviewed_architecture_variant'] = len(recovered(
        lambda link: link.get('architecture_reviewed_variant_status') == 'assigned'))
    row['controls_with_inventory_supported_divergent_architecture'] = len(recovered(
        lambda link: link.get('architecture_variant_status') == 'supported_divergent_architecture'))
    row['controls_with_inventory_divergence_review'] = len(recovered(
        lambda link: link.get('architecture_variant_status') == 'singleton_or_low_support_divergence_review'))
    row['final_alternate_family_controls'] = len(recovered(
        lambda link: link.get('final_assignment_role') == 'alternate_family'))
    for stage in ('stage2', 'final'):
        def accepted(link):
            return stage == 'stage2' or link.get('final_assignment_role', 'adhesome_family') == 'adhesome_family'

        named = recovered(lambda link: accepted(link) and bool(link[f'{stage}_family']))
        exact = recovered(lambda link: accepted(link) and link[f'{stage}_agreement'] == 'exact_family')
        broad = recovered(lambda link: accepted(link) and link[f'{stage}_agreement'] in ('exact_family', 'compatible_broad_family'))
        row.update({f'{stage}_named_controls': len(named),
                    f'{stage}_named_percent_homologous_controls': percent(len(named), len(homologous)),
                    f'{stage}_named_percent_all_controls': percent(len(named), len(cohort)),
                    f'{stage}_exact_family_controls': len(exact),
                    f'{stage}_exact_family_percent_homologous_labelled': percent(len(exact), len(homologous & labelled)),
                    f'{stage}_exact_or_broad_controls': len(broad),
                    f'{stage}_exact_or_broad_percent_homologous_labelled': percent(len(broad), len(homologous & labelled))})
    row['additional_exact_family_controls'] = row['final_exact_family_controls'] - row['stage2_exact_family_controls']
    row['controls_with_architecture_review_flag'] = len(recovered(lambda link: link['architecture_review']))
    row['controls_with_length_mismatch'] = len(recovered(lambda link: link['audit_join'] == 'length_mismatch'))
    return row


def benchmark(directory, labels_path, fasta_path, audit, canonical):
    labels = controls(labels_path, fasta_path, canonical)
    contract, species = search_inputs(directory, labels_path, fasta_path, labels, {code for code, _ in audit})
    inputs = [labels_path, fasta_path, directory / 'contract.json', directory / 'summary.json']
    all_links = []
    groups = defaultdict(lambda: defaultdict(list))
    for code in species:
        print(f'Architecture benchmark: joining saved homologues for {code}', flush=True)
        links, paths = species_links(directory / code, code, labels)
        inputs.extend(paths)
        for link in links:
            control = link['calibrator_id']
            label = labels[control]
            candidate = audit.get((code, link['protein_id']))
            join = ('absent_from_audit' if candidate is None else 'matched'
                    if candidate['length'] == link['target_length'] else 'length_mismatch')
            candidate = candidate if join == 'matched' else {}
            stage2_name = candidate.get('putative_audited_family', '')
            final_name = candidate.get('final_audited_family', '')
            final_scope = candidate.get('final_annotation_scope', '')
            stage2, final = canonical(stage2_name), canonical(final_name)
            link.update(control_role=label['control_role'], control_class=label['control_class'],
                        calibration_protein_name=label.get('protein_name', ''),
                        expected_families=';'.join(sorted(label['expected'])),
                        expected_broad_families=';'.join(sorted(label['expected_broad'])),
                        label_source=label['label_source'], audit_join=join,
                        stage2_grade=candidate.get('grade', ''), stage2_family=stage2_name if stage2 else '',
                        final_family=final_name if final else '',
                        stage2_agreement=agreement(stage2, label), final_agreement=agreement(final, label, final_scope),
                        final_decision=candidate.get('architecture_audit_decision', ''),
                        final_annotation_scope=final_scope, final_assignment_role=candidate.get('final_assignment_role', ''),
                        architecture_match=candidate.get('architecture_match', ''),
                        architecture_match_basis=candidate.get('architecture_match_basis', ''),
                        architecture_family_umbrella=candidate.get('architecture_family_umbrella', ''),
                        architecture_subfamily=candidate.get('architecture_subfamily', ''),
                        architecture_subfamily_status=candidate.get('architecture_subfamily_status', ''),
                        architecture_cdd_status=candidate.get('architecture_cdd_status', ''),
                        architecture_pfam_status=candidate.get('architecture_pfam_status', ''),
                        architecture_pfam_architecture_candidates=candidate.get('architecture_pfam_architecture_candidates', ''),
                        architecture_family_evidence_priority=candidate.get('architecture_family_evidence_priority', ''),
                        architecture_context_family_label=candidate.get('architecture_context_family_label', ''),
                        architecture_context_status=candidate.get('architecture_context_status', ''),
                        architecture_context_feature_domains=candidate.get('architecture_context_feature_domains', ''),
                        architecture_inventory_status=candidate.get('architecture_inventory_status', ''),
                        architecture_inventory_families=candidate.get('architecture_inventory_families', ''),
                        architecture_inventory_roles=candidate.get('architecture_inventory_roles', ''),
                        architecture_inventory_branches=candidate.get('architecture_inventory_branches', ''),
                        architecture_inventory_tiers=candidate.get('architecture_inventory_tiers', ''),
                        architecture_inventory_source_rows=candidate.get('architecture_inventory_source_rows', ''),
                        architecture_inventory_source_file=candidate.get('architecture_inventory_source_file', ''),
                        architecture_inventory_species_counts=candidate.get('architecture_inventory_species_counts', ''),
                        architecture_variant_status=candidate.get('architecture_variant_status', ''),
                        architecture_variant_relation=candidate.get('architecture_variant_relation', ''),
                        architecture_variant_domains=candidate.get('architecture_variant_domains', ''),
                        architecture_variant_annotation=candidate.get('architecture_variant_annotation', ''),
                        architecture_reviewed_variant_status=candidate.get('architecture_reviewed_variant_status', ''),
                        architecture_reviewed_variant_provenance=candidate.get('architecture_reviewed_variant_provenance', ''),
                        architecture_divergent_peer_provenance=candidate.get('architecture_divergent_peer_provenance', ''),
                        architecture_variant_member_count=candidate.get('architecture_variant_member_count', 0),
                        architecture_variant_species_count=candidate.get('architecture_variant_species_count', 0),
                        architecture_divergence_provenance=candidate.get('architecture_divergence_provenance', ''),
                        architecture_review=bool(candidate.get('architecture_review_flags')))
            for method, predicate in METHODS.items():
                if predicate(link):
                    groups[code, method][control].append(link)
                    groups['ANY_TARGET', method][control].append(link)
        all_links.extend(links)
    rates = []
    for code in [*species, 'ANY_TARGET']:
        for method in METHODS:
            for role in ('positive', 'negative', 'hard_negative', 'background_negative'):
                cohort = {key: label for key, label in labels.items()
                          if role in (label['control_role'], label['control_class'])}
                matches = {key: links for key, links in groups[code, method].items() if key in cohort}
                rates.append(metrics(code, method, role, cohort, matches))
    return rates, all_links, inputs, contract['thresholds']
