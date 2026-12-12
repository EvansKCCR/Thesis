"""Current evidence-based, deduplicated motif snapshot adapter."""

# Resolve source resources independently of the caller working directory.
import sys as _layout_sys
from pathlib import Path as _LayoutPath
_LAYOUT_BUNDLE_ROOT = next(p for p in _LayoutPath(__file__).resolve().parents
                          if (p/'config/layout_paths.json').is_file() and (p/'pipeline_paths.py').is_file())
if str(_LAYOUT_BUNDLE_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_LAYOUT_BUNDLE_ROOT))
from pipeline_paths import activate as _layout_activate, resource_path as _layout_resource
_layout_activate()

from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import hashlib
import json
from pathlib import Path
import re
import warnings
import curated_annotation as ca
import site_context as sc


def load(path,scope='adhesion'):
    path=_layout_resource(Path(path))
    if path.suffix.lower()=='.xlsx':
        from openpyxl import load_workbook
        book=load_workbook(path,read_only=True,data_only=True)
        try:
            sheet=book['Adhesion_core' if scope=='adhesion' else 'Master_library']
            rows=iter(sheet.values); header=next(rows)
            rules=[dict(zip(header,row)) for row in rows if row[0]]
            for name in ('Context_evidence','Evidence'):
                if name not in book.sheetnames:continue
                entries=iter(book[name].values); columns=next(entries)
                context={}
                for values in entries:
                    entry=dict(zip(columns,values)); rid=entry.get('rule_id')
                    if rid:context.setdefault(rid,[]).append(entry)
                for rule in rules:rule[name]=context.get(rule['rule_id'],[])
        finally:
            book.close()
        snapshot=dict(schema_version='1.0',rules=rules,context_filters_implemented=False)
    else:
        snapshot=json.loads(_layout_resource(path).read_text(encoding='utf-8'))
    required={'rule_id','motif_name','regex_python','scan_scope','context_requirements',
              'sequence_bearer','binding_reader','interpretation','regex_sha256'}
    rules=[]; ids=set(); patterns=set()
    for source in snapshot['rules']:
        rule={k:('' if v is None else v) for k,v in source.items()}
        if not required<=rule.keys():
            raise ValueError('Current motif rule schema is incomplete')
        if scope=='adhesion' and rule['scan_scope']!='adhesion_associated':
            continue
        mid,pattern=rule['rule_id'],rule['regex_python']
        if mid in ids or pattern in patterns:
            raise ValueError('Duplicate motif ID or regex in current snapshot: '+mid)
        ids.add(mid); patterns.add(pattern)
        if hashlib.sha256(pattern.encode()).hexdigest()!=rule['regex_sha256']:
            raise ValueError('Motif regex checksum mismatch: '+mid)
        with warnings.catch_warnings():
            warnings.simplefilter('error',FutureWarning)
            compiled=re.compile(pattern)
        if compiled.match(''):
            raise ValueError('Empty-matching motif: '+mid)
        rules.append(rule|dict(compiled=compiled))
    if not rules:
        raise ValueError('No current motif rules selected')
    return snapshot|dict(rules=rules)


def load_evidence(path,families,snapshot):
    if not path:return []
    sequences={(f,r['id']):r['sequence'] for f,rs in families.items() for r in rs}
    ids={r['rule_id'] for r in snapshot['rules']}
    result=[]
    with _layout_resource(Path(path)).open(encoding='utf-8-sig',newline='') as handle:
        reader=csv.DictReader(handle,delimiter='\t')
        required={'family','sequence_id','sequence_sha256','motif_id','start','end','criterion','status','source'}
        if not required<=set(reader.fieldnames or []):raise ValueError('Invalid site-evidence columns')
        for row in reader:
            key=row['family'],row['sequence_id']
            if key not in sequences or hashlib.sha256(sequences[key].encode()).hexdigest()!=row['sequence_sha256']:
                raise ValueError('Unknown sequence or stale evidence hash: '+str(key))
            if row['motif_id'] not in ids:raise ValueError('Use a current motif or variant ID: '+row['motif_id'])
            if row['status'] not in ('supported','contradicted') or not row['source'].strip() or not row['criterion'].strip():
                raise ValueError('Site evidence needs criterion, supported/contradicted status and source')
            a,b=int(row['start']),int(row['end'])
            if not 1<=a<=b<=len(sequences[key]):raise ValueError('Invalid site-evidence interval')
            result.append(row|dict(start=a,end=b))
    return result


FIELDS = ("family sequence_id stage1_hypotheses stage1_modules stage1_status motif_id library_id motif_name "
          "start end peptide site_group_id candidate_tier overlapping_domains predicted_topology_segment "
          "deeploc_localizations signalp_prediction context_requirements sequence_bearer binding_reader "
          "functional_hypothesis context_filter_status evidence_basis evidence_status source_class_ids source_row_ids "
          "source_url scan_scope site_evidence context_policy_version annotation_origin variant_ids "
          "network_parent_rules feature_types").split()


def site_group(rule):
    context = rule['context']
    if context in {'ecm_ligand', 'alpha_tail', 'beta_tail', 'paxillin_ld', 'collagen_ger'}:
        return context
    return rule.get('overlap_group') or rule['rule_id']


def annotation_rows(family, record, rules, context, stage1, evidence, policy, counts):
    pid, seq = record['id'], record['sequence']
    s1 = stage1.get(pid, {})
    hypotheses = s1.get('families') or [family]
    modules = s1.get('family_modules', {}).get(family, [])
    if not s1.get('family_modules') and len(hypotheses) == 1:
        modules = s1.get('modules', [])
    groups = defaultdict(list)
    for rule in rules:
        rid = rule['rule_id']
        reviewed = evidence.get((family, pid, rid), ())
        criteria = policy['contexts'][rule['context']]
        if criteria.get('verified_site') and not reviewed:
            counts['unconfigured_site_context_slots'] += 1
            continue
        if not sc.eligible(rule, criteria, sc.label(family), ' '.join(modules), context['domains'], policy):
            counts['ineligible_bearer_or_architecture_slots'] += 1
            continue
        for start, end, peptide in ca.occurrences(rule['compiled'], seq):
            candidate = sc.site_candidate(rule, seq, start, end, peptide, context)
            if not candidate:
                counts['position_conflict'] += 1
                continue
            a, b, peptide = candidate
            supplied = [r for r in reviewed if r['start'] <= a <= b <= r['end']]
            state = sc.assess_site(rule, criteria, a, b, seq, context, supplied)
            if state not in {'context_compatible_candidate', 'context_supported_candidate'}:
                counts[state] += 1
                continue
            groups[rule['scan_scope'], site_group(rule)].append((a, b, peptide, rule, state, supplied))
    for (scope, group), accepted in sorted(groups.items()):
        # Keep one representative per nested site in the same feature class.
        # Always retain the matching alternative IDs for traceability.
        kept = []
        for hit in sorted(accepted, key=lambda h: (h[0], h[1], h[3]['rule_id'])):
            a, b, *_ = hit
            match = next((batch for batch in kept if all(
                x[0] == a and x[1] == b or
                group in {'ecm_ligand', 'alpha_tail', 'collagen_ger', 'paxillin_ld'} and (
                    (a <= x[0] <= x[1] <= b) or (x[0] <= a <= b <= x[1]))
                for x in batch)), None)
            if match is None:
                kept.append([hit])
            else:
                match.append(hit)
                counts['redundant_rows_removed'] += 1
        for batch in kept:
            a, b, peptide, rule, state, supplied = min(batch, key=lambda h: (
                h[4] != 'context_supported_candidate', h[3]['origin'] != 'canonical', -(h[1]-h[0]), h[3]['rule_id']))
            variants = sorted({h[3]['variant_id'] for h in batch if h[3]['variant_id']})
            parents = sorted({h[3]['parent_rule_id'] for h in batch if h[3]['parent_rule_id']})
            counts['adhesion_core_rows' if scope == 'adhesion_associated' else 'regulatory_rows'] += 1
            counts['evolutionary_supported_sites'] += bool(variants)
            counts['context_supported_rows'] += state == 'context_supported_candidate'
            yield dict(family=family, sequence_id=pid, stage1_hypotheses=';'.join(hypotheses),
                stage1_modules=';'.join(modules), stage1_status=s1.get('status',''), motif_id=rule['rule_id'],
                library_id=rule['rule_id'], motif_name=rule['motif_name'], start=a, end=b, peptide=peptide,
                site_group_id=hashlib.sha256(f'{pid}|{group}|{a}|{b}|{peptide}'.encode()).hexdigest()[:16],
                candidate_tier=state, context_policy_version=policy['version'],
                overlapping_domains=';'.join(sorted({n for n,x,y in context['domains'] if a<=y and b>=x})),
                predicted_topology_segment=';'.join(sorted({n for n,x,y in context['topology'] if x<=a<=b<=y})),
                deeploc_localizations=context['localization'].get('deeploc_localizations',''),
                signalp_prediction=context['localization'].get('signalp_prediction',''),
                context_requirements=rule['context_requirements'], sequence_bearer=rule['sequence_bearer'],
                binding_reader=rule['binding_reader'], functional_hypothesis=policy['contexts'][rule['context']].get(
                    'claim', rule['interpretation']), context_filter_status='context_compatible',
                evidence_basis=rule.get('evidence_basis',''), evidence_status=rule.get('evidence_status',''),
                source_class_ids=rule.get('source_class_ids',''), source_row_ids=rule.get('source_row_ids',''),
                source_url=rule.get('source_url',''), scan_scope=scope, annotation_origin=rule['origin'],
                variant_ids=';'.join(variants), network_parent_rules=';'.join(parents),
                feature_types=';'.join(sorted({h[3].get('feature_type','') for h in batch}-{''})),
                site_evidence=';'.join(f"{r['criterion']}:{r['status']}:{r['source']}" for r in supplied))


def scan(snapshot, families, regions, evidence, out, write_tsv, sequence_context=None, stage1_context=None,
         *, policy, cdd_hits=()):
    sequence_context = sequence_context or {}
    stage1_context = stage1_context or {}
    reviewed = defaultdict(list)
    for row in evidence:
        reviewed[row['family'],row['sequence_id'],row['motif_id']].append(row)
    specific = defaultdict(list)
    for hit in cdd_hits:
        if hit['hit_type'] == 'specific' and float(hit['evalue']) <= 1e-3:
            specific[hit['family'],hit['sequence_id']].append(
                (hit['short_name'], int(hit['start']), int(hit['end'])))
    root = _layout_resource(Path(out))
    family_dir = root/'adhesion_motif_annotations_by_family'
    family_dir.mkdir(parents=True)
    counts = Counter()
    index = []
    with ExitStack() as stack:
        regulatory = None
        if any(r['scan_scope'] != 'adhesion_associated' for r in snapshot['rules']):
            file = stack.enter_context((root/'general_regulatory_motifs.tsv').open('w', encoding='utf-8', newline=''))
            regulatory = csv.DictWriter(file, fieldnames=FIELDS, delimiter='\t')
            regulatory.writeheader()
        for family, records in sorted(families.items()):
            slug = re.sub(r'[^A-Za-z0-9_.-]+','_',str(family)).strip('._') or 'family'
            name = f'{slug[:112]}.{hashlib.sha256(family.encode()).hexdigest()[:8]}.tsv'
            rows = 0
            with (family_dir/name).open('w', encoding='utf-8', newline='') as file:
                writer = csv.DictWriter(file, fieldnames=FIELDS, delimiter='\t')
                writer.writeheader()
                for record in records:
                    key = family, record['id']
                    context = sc.organize_regions([*regions[key], *specific[key]])
                    context['localization'] = sequence_context.get(key, {})
                    for row in annotation_rows(family, record, snapshot['rules'], context, stage1_context, reviewed,
                                               policy, counts):
                        if row['scan_scope'] == 'adhesion_associated':
                            writer.writerow(row)
                            rows += 1
                        else:
                            regulatory.writerow(row)
            index.append({'family':family, 'file':name, 'annotation_rows':rows})
    write_tsv(family_dir/'index.tsv', index, ['family','file','annotation_rows'])
    return dict(master_records=len(snapshot['rules']), sequence_annotation_rows=counts['adhesion_core_rows']+counts['regulatory_rows'],
        generic_hit_rows=counts['regulatory_rows'], context_filters_implemented=True, context_policy_version=policy['version'],
        supplied_site_context_evidence_used=bool(evidence), counts=dict(counts),
        context_supported_rows=counts['context_supported_rows'],
        warning='Passing context supports a candidate annotation. Functional state and binding require separate evidence.',
        summary_discrepancies=[])
