#!/usr/bin/env python3
"""Reconstruct the curated adhesome reference and tier policy; mine literature for review.
Python >=3.10. No internet access unless --pubmed is supplied.
Historical curation is replayed, not claimed to be de novo NLP classification.
"""
import argparse, collections, csv, hashlib, itertools, json, os, re, time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from openpyxl import load_workbook

VERSION = '1.0.0'
UNASSIGNED = 'Unassigned / insufficient adhesome evidence'
FIELDS = ['Adhesome_tier','Primary_functional_branch','Secondary_functional_branches',
          'Specific_module_or_role','Classification_confidence','Classification_basis',
          'Evidence_scope_and_caveat','Literature_codes','Literature_source_URLs']
INPUT_FIELDS = ['Specie','protein_id','Orthology_Orthogroup','putative_audited_family',
                'Consolidated_architecture','Pfam_architecture','NCBI_CDD_architecture',
                'missing_domain','repeated_unusual_insertion','family_support_level',
                'subtype_supported_identity_level','assignment_confidence','grade','length',
                'annotation_note','reference_schisto_specific','reference_annotation_support']
DICT_MAP = dict(zip(FIELDS[:8], ['Assigned_adhesome_tier','Primary_branch','Additional_branches',
    'Role','Classification_confidence','Assignment_basis','Caveat','Source_codes']))
BASE_QUERIES = [
 '("integrin adhesome"[Title/Abstract] OR "integrin adhesion complex"[Title/Abstract] OR "focal adhesion"[Title/Abstract]) AND (binding[Title/Abstract] OR recruitment[Title/Abstract] OR phosphorylation[Title/Abstract] OR mechanotransduction[Title/Abstract] OR trafficking[Title/Abstract])',
 '(Schistosoma[Title/Abstract] OR platyhelminthes[Title/Abstract] OR trematode[Title/Abstract]) AND (integrin[Title/Abstract] OR talin[Title/Abstract] OR vinculin[Title/Abstract] OR kindlin[Title/Abstract] OR "integrin-linked kinase"[Title/Abstract] OR parvin[Title/Abstract] OR PINCH[Title/Abstract])',
 '(("extracellular matrix"[Title/Abstract] OR "actin cytoskeleton"[Title/Abstract]) AND integrin[Title/Abstract]) AND (binding[Title/Abstract] OR assembly[Title/Abstract] OR regulation[Title/Abstract])'
]
# Explicit aliases are retrieval aids, NOT proof of entity identity or subtype equivalence.
# Ambiguous short symbols are deliberately omitted where possible; extend by --aliases.
ALIASES = {
 'ITGA':['alpha integrin','integrin alpha','alpha-integrin','integrin α','α-integrin','ITGA'],
 'ITGB':['beta integrin','integrin beta','beta-integrin','integrin β','β-integrin','ITGB','Smβ-Int1','Sm beta integrin'],
 'TLN':['talin','talin-1','talin-2','TLN1','TLN2'], 'VCL':['vinculin','VCL'],
 'KINDLIN':['kindlin','kindlin-1','kindlin-2','kindlin-3','FERMT1','FERMT2','FERMT3'],
 'ILK':['integrin-linked kinase','ILK'], 'PINCH':['PINCH','LIMS1','LIMS2'],
 'PARVIN':['parvin','alpha-parvin','beta-parvin','PARVA','PARVB','PARVG'],
 'FAK':['focal adhesion kinase','FAK','PTK2'], 'SRC':['Src','c-Src','Src-family kinase'],
 'SYK':['Syk','SmTK4','spleen tyrosine kinase'], 'PAXILLIN':['paxillin','PXN'],
 'NCK':['Nck','Nck1','Nck2'], 'ACTN':['alpha-actinin','α-actinin','ACTN1','ACTN2','ACTN3','ACTN4'],
 'ACTIN':['actin','G-actin','monomeric actin'], 'F_ACTIN':['F-actin','filamentous actin','actin filament','actin filaments'],
 'ACTOMYOSIN':['actomyosin'], 'MYOII':['myosin II','non-muscle myosin II','myosin-II'],
 'COFILIN':['cofilin','ADF/cofilin','CFL1','CFL2'], 'PROFILIN':['profilin','PFN1','PFN2'],
 'VASP':['VASP','Ena/VASP','vasodilator-stimulated phosphoprotein'], 'CORTACTIN':['cortactin','CTTN'],
 'ARP2':['Arp2','ACTR2'], 'ARP3':['Arp3','ACTR3'], 'ARPC2':['ARPC2'], 'WASP':['WASP','WASp','N-WASP'],
 'ABI':['Abi1','Abi2','Abl interactor'], 'GIT':['GIT1','GIT2','GIT/PIX'], 'PIX_PARTIAL':['alpha-PIX','beta-PIX','α-PIX','β-PIX','ARHGEF6','ARHGEF7'],
 'DOCK':['DOCK180','DOCK1','DOCK family','dedicator of cytokinesis'], 'RHO_FAMILY':['RhoA','RhoB','RhoC','Rac1','Rac2','Cdc42','Rho GTPase','Rho-family GTPase'],
 'ROCK':['ROCK1','ROCK2','Rho-associated kinase','ROCK kinase'], 'TENSIN':['tensin','TNS1','TNS2','TNS3','TNS4'],
 'SRCIN1':['SRCIN1','p140Cap'], 'SHC':['Shc','ShcA','SHC1'], 'GRB2':['Grb2','growth factor receptor-bound protein 2'],
 'SOS':['SOS1','SOS2','Son of sevenless'], 'RAS':['Ras','HRAS','KRAS','NRAS'], 'RAF':['RAF1','BRAF','ARAF','c-Raf','Raf kinase'],
 'ERK':['ERK1','ERK2','ERK1/2','extracellular signal-regulated kinase','MAPK1','MAPK3'],
 'RAP1':['Rap1','RAP1A','RAP1B'], 'RIAM':['RIAM','APBB1IP'], 'ZASP_LIKE':['ZASP','LDB3','Cypher'],
 'PI3K':['PI3K','phosphoinositide 3-kinase','PIK3CA','PIK3CB','PIK3CD','PIK3CG'],
 'PIK3R':['PIK3R1','PIK3R2','PIK3R3','PI3K regulatory subunit','p85α','p85 beta'],
 'PIPK':['phosphatidylinositol phosphate kinase','PIP kinase'], 'PIP5K':['PIP5K','PIP5K1A','PIP5K1B','PIP5K1C','phosphatidylinositol 4-phosphate 5-kinase'],
 'PIP2_LIPID':['PIP2','PtdIns(4,5)P2','PI(4,5)P2','phosphatidylinositol 4,5-bisphosphate'],
 'PIP3_LIPID':['PIP3','PtdIns(3,4,5)P3','PI(3,4,5)P3','phosphatidylinositol 3,4,5-trisphosphate'],
 'PI4P_LIPID':['PI4P','PtdIns4P','phosphatidylinositol 4-phosphate'], 'DAG_LIPID':['diacylglycerol','DAG'],
 'IP3_METABOLITE':['inositol 1,4,5-trisphosphate','IP3'], 'PTEN':['PTEN'], 'PDPK1':['PDPK1','3-phosphoinositide-dependent protein kinase-1'],
 'AKT':['Akt','AKT1','AKT2','AKT3','protein kinase B'], 'AKT_VARIANT':[],
 'MTOR':['mTOR','mechanistic target of rapamycin'], 'RAPTOR':['Raptor','RPTOR'], 'S6K':['S6K','S6K1','S6K2','RPS6KB1','RPS6KB2'],
 'GSK3':['GSK3','GSK3α','GSK3β','glycogen synthase kinase 3'],
 'PLC_BETA':['PLCβ','PLC-beta','phospholipase C beta','PLCB1','PLCB2','PLCB3','PLCB4'],
 'PKC_NOVEL':['novel PKC','PKCδ','PKCε','PKCη','PKCθ','PRKCD','PRKCE','PRKCH','PRKCQ'], 'DGK':['diacylglycerol kinase','DGK'],
 'CALPAIN':['calpain','CAPN1','CAPN2'], 'PPP1R12':['PPP1R12','MYPT1','MYPT2'], 'MLCK':['MLCK','myosin light chain kinase','MYLK'],
 'FILAMIN':['filamin','FLNA','FLNB','FLNC'], 'PLASTIN':['plastin','fimbrin','PLS1','PLS3','LCP1'], 'NEURABIN':['neurabin','spinophilin','PPP1R9A','PPP1R9B'],
 'RAB5':['Rab5','Rab5A','Rab5B','Rab5C'], 'RAB11':['Rab11','Rab11A','Rab11B'], 'RAB4_14':['Rab4','Rab4A','Rab4B','Rab14'],
 'EHD':['EHD1','EHD2','EHD3','EHD4','Eps15 homology domain-containing protein'], 'ENDOPHILIN':['endophilin','SH3GL1','SH3GL2','SH3GL3'],
 'ECM_MATRIX':['extracellular matrix','ECM','basement membrane'], 'LAMININ_ALPHA':['laminin alpha','laminin α','LAMA1','LAMA2','LAMA3','LAMA4','LAMA5'],
 'LAMININ_BETA':['laminin beta','laminin β','LAMB1','LAMB2','LAMB3','LAMB4'], 'LAMININ_CHAIN':['laminin','laminin gamma','laminin γ','LAMC1','LAMC2','LAMC3'],
 'COLLAGEN_IV':['collagen IV','type IV collagen','COL4A1','COL4A2'], 'PERLECAN':['perlecan','HSPG2'], 'SPONDIN':['spondin','F-spondin','SPON1','SPON2'],
 'MMP':['matrix metalloproteinase','matrix metalloproteinases','MMP2','MMP9','MMP14'],
 'ADAM':['ADAM protease','ADAM10','ADAM12','ADAM17','a disintegrin and metalloprotease'], 'ADAMTS':['ADAMTS','ADAMTS1','ADAMTS4','ADAMTS5'],
 'TOLLOID':['tolloid','BMP1','bone morphogenetic protein 1']}
CUES = {'binding':r'\b(bind(?:s|ing)?|bound|interact(?:s|ed|ion|ions|ing)?|dock(?:s|ed|ing)?|recogniz\w*|recognis\w*)\b',
 'association':r'\b(associat\w*|co[- ]?locali[sz]\w*|co[- ]?immunoprecipitat\w*|complex(?:es)?)\b',
 'recruitment':r'\b(recruit\w*|target\w*)\b', 'catalysis':r'\b(phosphorylat\w*|dephosphorylat\w*|cataly[sz]\w*|hydroly[sz]\w*|cleav\w*|proteoly\w*|convert\w*)\b',
 'regulation':r'\b(activat\w*|inhibit\w*|regulat\w*|stimulat\w*|suppress\w*)\b',
 'mechanics':r'\b(force[- ]dependent|mechanotransduction|tension|stretch\w*|unfold\w*)\b',
 'trafficking':r'\b(recycl\w*|endocyt\w*|internaliz\w*|internalis\w*|traffick\w*)\b'}


def now(): return datetime.now(timezone.utc).isoformat()
def txt(v): return '' if v is None else str(v).strip()
def jwrite(p,obj): p.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()
def digest(obj): return hashlib.sha256(json.dumps(obj,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
def read_sheet(wb,name):
    it=iter(wb[name].values); fields=[txt(x) for x in next(it)]
    if not all(fields) or len(fields)!=len(set(fields)): raise ValueError(f'Bad headers: {name}')
    return [dict(zip(fields,[txt(v) for v in row])) for row in it if any(v is not None for v in row)]
def csvread(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def csvwrite(p,rows,fields=None):
    if fields is None: fields=list(dict.fromkeys(k for row in rows for k in row))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='raise');w.writeheader();w.writerows(rows)
def require(rows,fields,label):
    if not rows or set(fields)-set(rows[0]): raise ValueError(f'{label}: missing fields {set(fields)-set(rows[0])}')
def key(r): return (r['Specie'],r['protein_id'])
def fingerprint(r): return digest({f:r.get(f,'') for f in INPUT_FIELDS})
def classified(r): return {f:r.get(f,'') for f in FIELDS}
def check_candidates(rows):
    require(rows, INPUT_FIELDS[:5], 'candidates')
    if any(not all(key(r)) or not r['putative_audited_family'] for r in rows): raise ValueError('Blank species, ID or audited family')
    if len({key(r) for r in rows})!=len(rows): raise ValueError('Duplicate candidate keys')


def make_classification(rows, old):
    """Learn a deterministic replay table from already reviewed decisions; not a predictor."""
    check_candidates(rows); require(rows,FIELDS+['Review_status'],'audited candidates')
    if any(r['Review_status'].lower()!='reviewed' for r in rows): raise ValueError('Bootstrap requires a fully reviewed candidate sheet')
    if any(not r['Adhesome_tier'] for r in rows): raise ValueError('Blank audited tier')
    oldmap={r['Audited_protein_family']:r for r in old}
    if len(oldmap)!=len(old): raise ValueError('Duplicate original family dictionary keys')
    groups=collections.defaultdict(list)
    for r in rows: groups[r['putative_audited_family']].append(r)
    defaults={}; overrides={}; known={}; compare=[]
    for fam, members in sorted(groups.items()):
        # Choose a real, observed complete decision tuple; deterministic lexicographic tie-break.
        counts=collections.Counter(tuple(r[f] for f in FIELDS) for r in members)
        chosen=sorted(counts, key=lambda t:(-counts[t],t))[0]
        default=dict(zip(FIELDS,chosen));defaults[fam]=default
        for r in members:
            k=json.dumps(key(r),ensure_ascii=False);known[k]=fingerprint(r)
            if classified(r)!=default: overrides[k]={'family':fam,'fingerprint':known[k],'decision':classified(r)}
        prior=oldmap.get(fam)
        compare.append({'family':fam,'candidate_count':len(members),'original_dictionary_match':bool(prior),
                        'original_tier':prior['Assigned_adhesome_tier'] if prior else '',
                        'reconciled_tier':default['Adhesome_tier'],'decision_variants':len(counts),
                        'tier_variants':len({r['Adhesome_tier'] for r in members}),
                        'override_count':sum(classified(r)!=default for r in members)})
    registry={'version':VERSION,'purpose':'Replay recorded audited classifications; NOT de novo biological inference',
              'classification_fields':FIELDS,'fingerprint_fields':INPUT_FIELDS,'experimental_missing_penalty':False,
              'defaults':defaults,'known_candidate_fingerprints':known,'overrides':overrides}
    return registry,compare


def apply_classification(rows, registry):
    check_candidates(rows); out=[]
    names=collections.defaultdict(list)
    def label(value):
        return re.sub(r'[^a-z0-9]+',' ',value.casefold().replace('α','alpha').replace('β','beta')).strip()
    for family in registry['defaults']:
        names[label(family)].append(family)
    for r in rows:
        fam=r['putative_audited_family']; k=json.dumps(key(r),ensure_ascii=False);fp=fingerprint(r)
        transfer=next((name for term in (fam,r.get('architecture_subfamily',''),r.get('architecture_family_umbrella',''))
                       if term for name in names.get(label(term),[]) if len(names[label(term)])==1),'')
        default=registry['defaults'].get(fam); matched=registry['known_candidate_fingerprints'].get(k)==fp
        override=registry['overrides'].get(k)
        if r.get('posthoc_status','').casefold()=='negative_excluded' or r.get('family_decision','').casefold() in {'negative','hard_negative','background_negative','excluded','rejected','negative_excluded'}:
            decision=dict.fromkeys(FIELDS,'');decision.update(Adhesome_tier=UNASSIGNED,Primary_functional_branch='Not assigned',Classification_basis='Explicit source negative-control exclusion retained')
            status='SOURCE_NEGATIVE_EXCLUDED'
        elif matched and default:
            decision=override['decision'] if override else default
            status='AUDITED_OVERRIDE_REPLAY' if override else 'AUDITED_DEFAULT_REPLAY'
        elif r.get('Review_status','').lower() == 'reviewed' and all(r.get(f) for f in ('Adhesome_tier','Classification_basis')):
            decision=classified(r)
            status='EXPLICIT_REVIEWED_ASSIGNMENT'
        elif transfer and registry['defaults'][transfer]['Adhesome_tier'] != UNASSIGNED and r.get('architecture_match') in {
                'exact','exact match','exact but divergent','exact_divergent','exact_but_divergent','partial','partial with extra feature substitution'} and r.get('final_audited_family') == fam and r.get('final_annotation_scope') in {
                'specific_family','broad_family','divergent_family','architecture_family_candidate','fragment_candidate'}:
            decision=dict(registry['defaults'][transfer])
            decision['Classification_confidence']='Provisional architecture-supported family transfer'
            decision['Classification_basis']='Reviewed family dictionary ('+transfer+') and candidate-specific architecture: '+r.get('architecture_match_basis','')
            status='PROVISIONAL_ARCHITECTURE_SUPPORTED_TIER'
        else:
            # Fail closed for novel or altered molecular evidence, even when family name matches.
            decision=dict.fromkeys(FIELDS,'');decision.update(Adhesome_tier=UNASSIGNED,Primary_functional_branch='Not assigned',
                     Specific_module_or_role='Pending candidate-specific review',Classification_confidence='Unassigned',
                     Classification_basis='New or changed candidate; historical decision not transferable',
                     Evidence_scope_and_caveat='Family default is provisional; no experimental-data penalty')
            status='REVIEW_REQUIRED'
        row=dict(r)
        row.update(decision);row['Review_status']='Reviewed' if (matched and default) or status=='EXPLICIT_REVIEWED_ASSIGNMENT' else 'Pending review'
        row['Classification_replay_status']=status;row['Proposed_family_default_tier']=default['Adhesome_tier'] if default else ''
        row['Reference_family_for_tier']=transfer if status=='PROVISIONAL_ARCHITECTURE_SUPPORTED_TIER' else fam if default else ''
        out.append(row)
    return out


def freeze_registry(args):
    """Consolidate the reviewed reference, role dictionary and assessment registry once."""
    from build_family_requirement_assessment import INPUTS
    from family_requirement_sources import fasta, sequence_digest, read_rows, keyed

    root = args.library
    workbook = load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        candidates = read_sheet(workbook, 'Audited_family_assignment')
        dictionary = read_sheet(workbook, 'Family_dictionary') if 'Family_dictionary' in workbook.sheetnames else []
        spec = json.loads(args.spec.read_text(encoding='utf-8-sig'))
        classification, _ = make_classification(candidates, dictionary)
        sources = extract_sources(workbook, spec)
    finally:
        workbook.close()
    files = [args.workbook, args.spec, args.policy, args.fasta]
    files += [root / name for name in INPUTS.values()]
    files += [root / name for name in ('schistosoma_adhesome_node_evidence.csv', 'schistosoma_adhesome_proposed_edges.csv',
                                      'edge_feature_evidence.csv')]
    data = {key: list(read_rows(root / name)) for key, name in INPUTS.items()}
    members = keyed(data.pop('candidates'), 'protein_id')
    data.pop('targets')
    nodes = keyed(read_rows(root / 'schistosoma_adhesome_node_evidence.csv'), 'protein_id')
    edges = list(read_rows(root / 'schistosoma_adhesome_proposed_edges.csv'))
    features = list(read_rows(root / 'edge_feature_evidence.csv'))
    templates, _ = build_templates(edges, spec)
    sequences = fasta(args.fasta)
    reviewed = keyed(candidates, 'protein_id')
    roles = collections.defaultdict(set)
    known_nodes, nonprotein = {}, {}
    for pid, node in nodes.items():
        role = node['Network_role']
        if node['Node_type'] != 'protein':
            nonprotein[pid] = {k:node[k] for k in ('protein_id','Species','Network_role','Node_type','protein_name','Current_adhesome_tier','Primary_functional_branch','Node_membership','Node_claim_status')}
            continue
        candidate = reviewed[pid]
        if (node['Species'],node['putative_audited_family'],node['Orthogroup']) != (candidate['Specie'],candidate['putative_audited_family'],candidate['Orthology_Orthogroup']):
            raise ValueError('Reviewed node identity changed: '+pid)
        roles[node['putative_audited_family']].add(role)
        known_nodes[pid] = dict(family=node['putative_audited_family'],species=node['Species'],orthogroup=node['Orthogroup'],
            role=role, fingerprint=fingerprint(candidate), sequence_sha256=sequence_digest(sequences[pid]),
            existing_candidate_rule_ids=members[pid]['existing_candidate_rule_ids'], membership=node['Node_membership'])
    if any(len(values)!=1 for values in roles.values()):
        raise ValueError('Conflicting exact-family role assignments require explicit subtype mapping')
    feature_map = collections.defaultdict(list)
    for item in features:
        feature_map[item['Edge_ID']].append({k:item[k] for k in ('Endpoint','protein_id','Requirement')})
    seed_fields = ('Edge_ID','Species','Template_ID','Source_protein_id','Target_protein_id','Source_node_type','Target_node_type',
        'Source_role','Target_role','Interaction_type','Mechanism','Complementary_features_to_validate','Evidence_origin','Source_url',
        'Edge_confidence','Alternative_A_count','Alternative_B_count','Alternative_A_IDs','Alternative_B_IDs','Biological_scope',
        'Interface_resolution','Edge_direction_meaning','Pair_evidence_scope','Expected_A_rules','Expected_B_rules','Rule_category',
        'Expected_mechanism','Context_gate','Scanability','Rule_source_url','Claim_status')
    seeds = [{k:edge.get(k,'') for k in seed_fields} | {'requirements':feature_map[edge['Edge_ID']]} for edge in edges]
    for template in templates:
        patterns = {}
        for edge in seeds:
            if edge['Template_ID'] != template['template_id']:
                continue
            # Preserve variations in mechanism, endpoint requirements and context.
            fields = {k:edge[k] for k in seed_fields if k not in ('Edge_ID','Species','Source_protein_id','Target_protein_id',
                'Alternative_A_count','Alternative_B_count','Alternative_A_IDs','Alternative_B_IDs','Edge_confidence','Interface_resolution')}
            fields['pair_requirements'] = sorted({r['Requirement'] for r in edge['requirements'] if r['Endpoint']=='PAIR'})
            fields['endpoint_a_requirements'] = sorted({r['Requirement'] for r in edge['requirements'] if r['Endpoint']=='A'})
            fields['endpoint_b_requirements'] = sorted({r['Requirement'] for r in edge['requirements'] if r['Endpoint']=='B'})
            key = digest(fields)
            pattern = patterns.setdefault(key, fields | {'source_families':set(), 'target_families':set()})
            for side in ('Source','Target'):
                pid=edge[f'{side}_protein_id']
                if pid in known_nodes:
                    pattern[f'{side.lower()}_families'].add(known_nodes[pid]['family'])
        template['projection_patterns'] = [{'pattern_id':key[:16],**value,
            'source_families':sorted(value['source_families']), 'target_families':sorted(value['target_families'])}
            for key,value in sorted(patterns.items())]
    policy = json.loads(args.policy.read_text(encoding='utf-8-sig'))
    reference = dict(version=VERSION, source_sha256={p.name:sha(p) for p in files}, templates=templates,
        classification=classification, literature=sources, role_aliases=ALIASES,
        family_roles={family:next(iter(value)) for family,value in sorted(roles.items())},
        known_nodes=known_nodes, nonprotein_nodes=nonprotein, curated_edges=seeds,
        family_requirements=data, motif_rules=spec['rules'], motif_policy=policy,
        species_aliases={pid.split('__',1)[0]:row['Specie'] for pid,row in reviewed.items() if '__' in pid},
        historical_notes={'source_dictionary_available':bool(dictionary),'reference_template_count':len(templates),
            'source_mining_status':'Literature references retained; new text-mined relationships require review.'})
    if args.assessment_manifest:
        saved=json.loads(args.assessment_manifest.read_text(encoding='utf-8-sig'))
        reference['assessment_evidence_contract']=dict(files={key:saved['files'][key]['sha256'] for key in ('fasta','cdd','catalysis','evolutionary','topology')},
            motif_files=saved['motif_files'],pfam_accessions=saved['verified_pfam_accessions'],
            family_requirements_sha256=digest(data),motif_policy_sha256=digest(policy),source_manifest_sha256=sha(args.assessment_manifest))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        raise FileExistsError(args.output)
    jwrite(args.output,reference)
    print(f'Frozen {len(templates)} templates, {len(classification["defaults"])} exact family defaults, {len(known_nodes)} reviewed protein roles')


def extract_sources(wb,spec):
    sources=[]
    for row in (wb['Methodology_and_sources'].values if 'Methodology_and_sources' in wb.sheetnames else []):
        vals=[txt(v) for v in row]
        if len(vals)>=5 and re.match(r'^https?://',vals[3]):
            sources.append(dict(source_code=vals[0],citation=vals[1],title=vals[2],url=vals[3],scope=vals[4],origin='workbook_classification_bibliography'))
    for r in read_sheet(wb,'Schisto_specific_literature') if 'Schisto_specific_literature' in wb.sheetnames else []:
        sources.append(dict(source_code=r['Reference_code'],citation=r['Study'],title=r['Title'],url=r['Source_URL'],scope=r['Evidence_scope'],origin='workbook_schistosome_bibliography',doi=r['DOI']))
    for r in spec.get('source_urls',[]):
        if len(r)>=4: sources.append(dict(source_code=r[0],citation=r[1],title='',url=r[2],scope=r[3],origin='legacy_motif_registry'))
    # Preserve source labels and scopes even if several point to the same publication.
    for t in spec.get('templates',[]):
        if t.get('Source_URL'): sources.append(dict(source_code=t.get('Source_code',''),citation='',title='',url=t['Source_URL'],scope=t.get('Evidence_origin',''),origin='legacy_template_provenance'))
    unique={json.dumps(r,sort_keys=True):r for r in sources}
    return list(unique.values())


def build_templates(edges,spec):
    fields=['Edge_ID','Template_ID','Source_role','Target_role','Source_node_type','Target_node_type','Interaction_type','Mechanism','Complementary_features_to_validate','Biological_scope']
    require(edges,fields,'edges')
    if len({e['Edge_ID'] for e in edges})!=len(edges): raise ValueError('Duplicate edge IDs')
    legacy={t['Template_ID']:t for t in spec.get('templates',[])}
    groups=collections.defaultdict(list)
    for e in edges: groups[e['Template_ID']].append(e)
    if not groups:
        raise ValueError('No curated mechanistic templates in the supplied edge library')
    if set(legacy) - set(groups):
        raise ValueError('Curated templates missing from the supplied edge library: '+', '.join(sorted(set(legacy)-set(groups))))
    templates=[];variants=[]
    for tid,members in sorted(groups.items()):
        for f in ['Source_role','Target_role','Source_node_type','Target_node_type']:
            if len({r[f] for r in members})!=1: raise ValueError(f'{tid}: inconsistent {f}')
        first=members[0];old=legacy.get(tid)
        role_match=bool(old and (old['Interactor_A_role'],old['Interactor_B_role'])==(first['Source_role'],first['Target_role']))
        # Preserve old definitions, but never auto-transfer their endpoint rule references across changed identities.
        bins=collections.defaultdict(list)
        for e in members: bins[tuple(e[f] for f in fields[6:])].append(e)
        vv=[]
        for i,(v,items) in enumerate(sorted(bins.items()),1):
            entry=dict(zip(fields[6:],v));entry.update(variant_id=f'{tid}.v{i}',edge_count=len(items),edge_ids=[e['Edge_ID'] for e in items],
                edge_confidence_counts=dict(collections.Counter(e.get('Edge_confidence','') for e in items)),
                species=sorted({e['Species'] for e in items}))
            vv.append(entry);variants.append({'Template_ID':tid,**{k:v for k,v in entry.items() if k not in ('edge_ids','edge_confidence_counts','species')}})
        templates.append({'template_id':tid,'source_role':first['Source_role'],'target_role':first['Target_role'],
            'source_node_type':first['Source_node_type'],'target_node_type':first['Target_node_type'],
            'directionality':'REVIEW_MECHANISM; source/target layout is not necessarily causal direction',
            'variants':vv,'edge_count':len(members),'legacy_definition':old,
            'legacy_role_match':role_match,
            'source_status':('LEGACY_REFERENCE_LINK_RETAINED' if role_match else 'LEGACY_ROLE_REVIEW_REQUIRED') if old and old.get('Source_URL') else 'SOURCE_SPECIFIC_REVIEW_REQUIRED',
            'claim_status':'EVIDENCE_BASED_HYPOTHESIS','experimental_missing_penalty':False})
    return templates,variants


def queries_for_templates(templates,aliases):
    records=[{'query_id':f'Q{i:03d}','template_id':'','query':q} for i,q in enumerate(BASE_QUERIES,1)]
    for t in templates:
        a,b=t['source_role'],t['target_role']
        def term(role):
            return '('+' OR '.join('"'+x.replace('"','')+'"[Title/Abstract]' for x in aliases.get(role,[])[:5])+')'
        if aliases.get(a) and aliases.get(b): records.append({'query_id':t['template_id'],'template_id':t['template_id'],
            'query':term(a)+' AND '+term(b)+' AND (binding[Title/Abstract] OR interaction[Title/Abstract] OR regulation[Title/Abstract] OR recruitment[Title/Abstract] OR complex[Title/Abstract] OR phosphorylation[Title/Abstract])'})
    return records


def pubmed(queries,args,out):
    if not args.email: raise ValueError('--pubmed requires --email (NCBI contact)')
    cache=out/'pubmed_cache';cache.mkdir(exist_ok=True);logs=[];pmids=set()
    def request(endpoint,params):
        # Do not cache/log API key or contact address in request metadata.
        cachefile=cache/(digest([endpoint,params])+'.xml')
        if cachefile.exists(): return ET.fromstring(cachefile.read_bytes())
        data={**params,'tool':'adhesome_reference_builder','email':args.email}
        if os.getenv('NCBI_API_KEY'): data['api_key']=os.environ['NCBI_API_KEY']
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+endpoint+'.fcgi?'+urlencode(data)
        for attempt in range(4):
            time.sleep(0.4)
            try:
                with urlopen(Request(url,headers={'User-Agent':'adhesome_reference_builder/1.0'}),timeout=60) as res: raw=res.read()
                root=ET.fromstring(raw)
                if root.find('.//ERROR') is not None or root.find('.//ErrorList') is not None: raise ValueError('NCBI returned error XML')
                cachefile.write_bytes(raw);return root
            except (HTTPError,URLError,TimeoutError) as exc:
                if attempt==3: raise RuntimeError(f'NCBI {endpoint} failed: {type(exc).__name__}') from None
                time.sleep(2**attempt)
        raise RuntimeError('Unreachable')
    for q in queries:
        p={'db':'pubmed','term':q['query'],'retmax':args.retmax,'retmode':'xml','sort':'relevance'}
        root=request('esearch',p);ids=[x.text for x in root.findall('./IdList/Id') if x.text];pmids.update(ids)
        logs.append({**q,'total_matches':root.findtext('Count'),'retrieved':len(ids),'pmids':ids,'recorded_at':now(),'search_translation':root.findtext('QueryTranslation')})
        jwrite(out/'pubmed_search_log.json',logs)
    records=[]
    for start in range(0,len(pmids),100):
        root=request('efetch',{'db':'pubmed','id':','.join(sorted(pmids,key=int)[start:start+100]),'retmode':'xml'})
        for a in root.findall('./PubmedArticle'):
            pmid=a.findtext('./MedlineCitation/PMID');article=a.find('./MedlineCitation/Article')
            if article is None or not pmid: continue
            title=article.find('ArticleTitle');abstract='\n'.join(''.join(x.itertext()) for x in article.findall('./Abstract/AbstractText'))
            ids={x.attrib.get('IdType',''):x.text for x in a.findall('./PubmedData/ArticleIdList/ArticleId')}
            records.append({'doc_id':'PMID:'+pmid,'pmid':pmid,'doi':ids.get('doi',''),'pmcid':ids.get('pmc',''),
                            'title':''.join(title.itertext()) if title is not None else '', 'text':abstract,'locator':'abstract',
                            'url':'https://pubmed.ncbi.nlm.nih.gov/'+pmid+'/'})
    jwrite(out/'pubmed_records.json',records)
    return records


def local_documents(folder):
    if not folder:return []
    if not folder.is_dir():raise ValueError(f'Local corpus folder not found: {folder}')
    # Text extraction only; no OCR and no claim that tables or figures were understood.
    import fitz
    docs=[]
    for p in sorted(folder.glob('*.pdf')):
        with fitz.open(p) as d:
            id='PDF:'+sha(p)[:16];title=(d.metadata or {}).get('title') or p.name
            for i,page in enumerate(d,1):
                text=page.get_text(sort=True)
                if text.strip(): docs.append({'doc_id':id,'title':title,'text':text,'locator':f'page {i}','url':'','local_file':p.name})
    for p in sorted(folder.glob('*.txt')):
        docs.append({'doc_id':'TXT:'+sha(p)[:16],'title':p.name,'text':p.read_text(encoding='utf-8',errors='replace'),'locator':'text','url':'','local_file':p.name})
    return docs


def mine(docs,aliases,templates):
    term_roles=collections.defaultdict(set)
    for role,terms in aliases.items():
        for term in terms:
            if term.strip():term_roles[term.casefold()].add(role)
    # Longest-first alternation avoids overlapping matches and repeated scans per sentence.
    terms=sorted(term_roles,key=lambda x:(-len(x),x))
    pattern=re.compile(r'(?<![\w])(?:'+ '|'.join(re.escape(t) for t in terms)+r')(?![\w])',re.I)
    known=collections.defaultdict(list)
    for t in templates: known[tuple(sorted((t['source_role'],t['target_role'])))].append(t['template_id'])
    results=[];seen=set()
    for d in docs:
        text=re.sub(r'(?<=\w)-\s*\n\s*(?=\w)','',d['text']);text=re.sub(r'\s+',' ',text)
        for no,s in enumerate(re.split(r'(?<=[.!?])\s+(?=[A-ZΑ-Ω0-9])',text),1):
            if len(s)<25 or len(s)>2500: continue
            cues=[k for k,v in CUES.items() if re.search(v,s,re.I)]
            if not cues:continue
            chosen=[(m.start(),m.end(),role,m.group()) for m in pattern.finditer(s)
                    for role in sorted(term_roles.get(m.group().casefold(),set()))]
            roles=sorted({h[2] for h in chosen})
            if not 2<=len(roles)<=6:continue
            for a,b in itertools.combinations(roles,2):
                rid='M'+digest([d['doc_id'],d['locator'],s,a,b])[:20]
                if rid in seen:continue
                seen.add(rid);results.append({'mining_id':rid,'document_id':d['doc_id'],'source_url':d.get('url',''),'doi':d.get('doi',''),'title':d['title'],'local_file':d.get('local_file',''),'locator':d['locator'],'sentence_index':no,'role_A':a,'role_B':b,
                    'entity_mentions':'; '.join(sorted({h[3] for h in chosen if h[2] in (a,b)})), 'matched_templates':';'.join(known[(a,b)]),'relation_cues':';'.join(cues),
                    'uncertainty_or_negation_flag':bool(re.search(r'\b(not|no|neither|failed|lack\w*|may|might|could|suggest\w*|hypothesi\w*|unknown)\b',s,re.I)),
                    'sentence':s,'review_status':'PENDING','approved_template_id':'','reviewed_mechanism':'','reviewed_direction':'','experimental_modality':'','species_context':'','reviewer':'','review_date':'','review_note':''})
    return results


def build(args):
    out=args.output;out.mkdir(parents=True,exist_ok=True)
    wb=load_workbook(args.workbook,read_only=True,data_only=True)
    candidates=read_sheet(wb,'Audited_family_assignment');old=read_sheet(wb,'Family_dictionary') if 'Family_dictionary' in wb.sheetnames else []
    spec=json.loads(args.spec.read_text(encoding='utf-8'));edges=csvread(args.edges)
    templates,variants=build_templates(edges,spec)
    sources=extract_sources(wb,spec);wb.close()
    registry,comparison=make_classification(candidates,old)
    classified_rows=apply_classification(candidates,registry)
    mismatch=[key(a) for a,b in zip(candidates,classified_rows) if classified(a)!=classified(b)]
    if mismatch: raise AssertionError(f'Classification replay mismatch: {mismatch[:5]}')
    aliases={k:list(v) for k,v in ALIASES.items()}
    if args.aliases: aliases.update(json.loads(args.aliases.read_text(encoding='utf-8')))
    jwrite(out/'role_aliases.json',aliases)
    queries=queries_for_templates(templates,aliases)
    csvwrite(out/'literature_queries.csv',queries)
    csvwrite(out/'reference_literature.csv',sources)
    jwrite(out/'reference_templates_98.json',{'version':VERSION,'origin':'Reconstructed from existing edge library; not de novo mining','templates':templates})
    csvwrite(out/'template_variants.csv',variants)
    csvwrite(out/'template_source_review.csv',[{'template_id':t['template_id'],'source_role':t['source_role'],'target_role':t['target_role'],'status':t['source_status'],'legacy_source_url':(t['legacy_definition'] or {}).get('Source_URL',''),'additional_reviewed_source_url':'','reviewer':'','review_note':''} for t in templates])
    jwrite(out/'tier_classification_registry.json',registry)
    csvwrite(out/'reconciled_family_dictionary.csv',[{'Audited_protein_family':f,**v} for f,v in registry['defaults'].items()])
    csvwrite(out/'family_dictionary_audit.csv',comparison)
    csvwrite(out/'candidate_classification_overrides.csv',[{'Specie':json.loads(k)[0],'protein_id':json.loads(k)[1],'family':v['family'],**v['decision']} for k,v in registry['overrides'].items()], ['Specie','protein_id','family']+FIELDS)
    csvwrite(out/'classified_adhesome_candidates.csv',classified_rows)
    docs=local_documents(args.pdf_dir)
    if args.pubmed: docs+=pubmed(queries if args.pair_queries else queries[:3],args,out)
    mined=mine(docs,aliases,templates)
    queue_fields=['mining_id','document_id','source_url','doi','title','local_file','locator','sentence_index','role_A','role_B','entity_mentions','matched_templates','relation_cues','uncertainty_or_negation_flag','sentence','review_status','approved_template_id','reviewed_mechanism','reviewed_direction','experimental_modality','species_context','reviewer','review_date','review_note']
    csvwrite(out/'literature_mining_review_queue.csv',mined,queue_fields)
    # A mining hit is not a citation or an interaction; never auto-add it to the reference.
    summary={'version':VERSION,'created_utc':now(),'source_sha256':{p.name:sha(p) for p in [args.workbook,args.edges,args.spec]},
        'templates':len(templates),'template_variants':len(variants),'projected_edges':len(edges),'legacy_source_linked_templates':sum(bool((t['legacy_definition'] or {}).get('Source_URL')) for t in templates),
        'legacy_role_review_required':sum(t['source_status']=='LEGACY_ROLE_REVIEW_REQUIRED' for t in templates),
        'candidates':len(candidates),'orthogroups':len({r['Orthology_Orthogroup'] for r in candidates}),
        'original_family_dictionary_entries':len(old),'reconciled_family_defaults':len(registry['defaults']),'candidate_overrides':len(registry['overrides']),
        'candidates_without_original_dictionary_match':sum(r['candidate_count'] for r in comparison if not r['original_dictionary_match']),
        'replay_mismatches':len(mismatch),'tier_counts':dict(collections.Counter(r['Adhesome_tier'] for r in classified_rows)),
        'mixed_tier_orthogroups':sum(len({r['Adhesome_tier'] for r in rr})>1 for rr in group_by(candidates,'Orthology_Orthogroup').values()),
        'source_manifest_rows':len(sources),'mined_documents':len({d['doc_id'] for d in docs}),'mining_queue_rows':len(mined),'pubmed_run':bool(args.pubmed),
        'experimental_missing_penalty':False,'limitations':['Historical template provenance is incomplete for templates not present in legacy registry.','Mining is a rule-based co-mention/cue screen, not verified relation extraction.','Tier replay preserves audited decisions; not independent validation or an autonomous classifier.']}
    jwrite(out/'build_report.json',summary);print(json.dumps(summary,indent=2,ensure_ascii=False))

def group_by(rows,f):
    d=collections.defaultdict(list)
    for r in rows:d[r[f]].append(r)
    return d


def classify(args):
    wb=load_workbook(args.workbook,read_only=True,data_only=True);rows=read_sheet(wb,args.sheet);wb.close()
    registry=json.loads(args.registry.read_text(encoding='utf-8'));result=apply_classification(rows,registry)
    args.output.parent.mkdir(parents=True,exist_ok=True);csvwrite(args.output,result)
    print(dict(collections.Counter(r['Classification_replay_status'] for r in result)))


def curate(args):
    """Attach explicitly reviewed literature statements to a separate reference version."""
    registry=json.loads(args.registry.read_text(encoding='utf-8'))
    templates={t['template_id']:t for t in registry['templates']}
    records=csvread(args.review)
    approved=[]; seen=set()
    for r in records:
        if r.get('review_status','').strip().upper()!='APPROVED':continue
        tid=r.get('approved_template_id','').strip();t=templates.get(tid)
        if t is None: raise ValueError(f"{r.get('mining_id')}: unknown approved template {tid}")
        if set((r.get('role_A'),r.get('role_B')))!=set((t['source_role'],t['target_role'])):
            raise ValueError(f"{r.get('mining_id')}: reviewed roles do not match {tid}")
        required=['mining_id','document_id','locator','reviewed_mechanism','reviewed_direction','experimental_modality','species_context','reviewer','review_date']
        if any(not r.get(f,'').strip() for f in required):raise ValueError(f"{r.get('mining_id')}: incomplete reviewer/provenance fields")
        if not (r.get('source_url','').strip() or r.get('doi','').strip() or r.get('local_file','').strip()):raise ValueError('Missing source locator')
        if r['mining_id'] in seen:raise ValueError('Duplicate approved mining ID')
        seen.add(r['mining_id']);approved.append(r)
    for r in approved:
        t=templates[r['approved_template_id']]
        t.setdefault('reviewed_literature_assertions',[])
        if r['mining_id'] not in {x['mining_id'] for x in t['reviewed_literature_assertions']}:
            # A reviewed assertion is not automatically an exact parasite-pair validation.
            t['reviewed_literature_assertions'].append({k:v for k,v in r.items() if k!='sentence'})
    registry['curation_note']='Human-approved assertions appended; original mechanisms and variant definitions unchanged.'
    registry['approved_assertions_in_this_run']=len(approved)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    if args.output.resolve()==args.registry.resolve():raise ValueError('Choose a new output path; preserve baseline registry')
    jwrite(args.output,registry);print(f'Attached {len(approved)} reviewed records; retained {len(templates)} templates.')


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    f=sub.add_parser('freeze',help='Compile the reviewed molecular reference and mechanism registry')
    for name in ('workbook','library','spec','policy','fasta','output'):
        f.add_argument('--'+name,type=Path,required=True)
    f.add_argument('--assessment-manifest',type=Path,help='Optional previous assessment input manifest for exact reviewed-score reuse')
    f.set_defaults(func=freeze_registry)
    b=sub.add_parser('build',help='Export curated baseline and optionally mine local/PubMed text')
    b.add_argument('--workbook',type=Path,default=Path('adhesome_candidates_list.xlsx'))
    b.add_argument('--edges',type=Path,default=Path('schistosoma_adhesome_proposed_edges.csv'))
    b.add_argument('--spec',type=Path,default=Path('schistosoma_adhesome_motif_pipeline_spec_evolutionary.json'))
    b.add_argument('--output',type=Path,default=Path('adhesome_reference_output'))
    b.add_argument('--pdf-dir',type=Path,help='Optional folder of lawful local PDF/text corpus (nonrecursive)')
    b.add_argument('--aliases',type=Path,help='Optional JSON role-to-alias-list overrides')
    b.add_argument('--pubmed',action='store_true',help='Run live PubMed queries and fetch abstracts')
    b.add_argument('--email',help='NCBI contact email');b.add_argument('--pair-queries',action='store_true',help='Also run eligible template-specific queries')
    b.add_argument('--retmax',type=int,default=50,choices=range(1,501),metavar='1–500',help='Maximum PubMed IDs per query; not exhaustive')
    b.set_defaults(func=build)
    c=sub.add_parser('classify',help='Replay frozen audited classifications; flag new/changed candidates')
    c.add_argument('--workbook',type=Path,required=True);c.add_argument('--sheet',default='Audited_family_assignment');c.add_argument('--registry',type=Path,required=True);c.add_argument('--output',type=Path,required=True);c.set_defaults(func=classify)
    r=sub.add_parser('curate',help='Attach human-approved literature assertions without altering template count')
    r.add_argument('--registry',type=Path,required=True);r.add_argument('--review',type=Path,required=True);r.add_argument('--output',type=Path,required=True);r.set_defaults(func=curate)
    a=p.parse_args();a.func(a)
if __name__=='__main__':main()
