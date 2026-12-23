"""Reference-orthogroup transfer with categorical, candidate-specific compatibility.

Reads the curated OT workbooks and existing sequence evidence. No sequence
search, motif scan, interaction weighting or molecular-state inference is run.
"""
import argparse
import csv
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path
import re
import tempfile

from openpyxl import load_workbook
import sys
if str(Path(__file__).resolve().parents[2]) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from resource_library.post_analysis.family_reconciliation import family_key, candidate_report, reconcile_orthogroups, select_species, load_portable_aliases

csv.field_size_limit(2_147_483_647)
C, P, I, U, N, M = ('COMPATIBLE', 'PARTIALLY_COMPATIBLE', 'INCOMPATIBLE',
                    'UNASSESSED', 'NOT_APPLICABLE', 'MECHANISM_UNRESOLVED')
STATES = {C, P, I, U, N, M}
NODE_FILE = 'atlas_consensus_orthogroup_nodes.tsv'
EDGE_FILE = 'atlas_consensus_reference_edges.tsv'
SCHEMA = 'orthogroup_consensus_v1.1'
ROOT = Path(__file__).resolve().parents[2]

# Exact semantic correspondence to existing evaluators. Missing entries are
# deliberately unassessed. D/S/K correspond to the domain, sequence/interface
# and catalytic rows of the OT ledger, respectively. An existing component
# evaluator cannot establish the complete binding interface by itself.
RULES = {
    'OT001': {'AD':'GRB2_SH3', 'BD':'@ADAM_MEMBRANE'},
    'OT002': {'AD':'SRC_SH3', 'AK':'KIN_LYS KIN_HRD KIN_DFG', 'BD':'@ADAM_MEMBRANE'},
    'OT027': {'AD':'FAK_FAT', 'AS':'FAK_GRB2_PY', 'BD':'GRB2_SH2'},
    'OT035': {'AD':'FAK_FERM_KIN_FAT', 'AS':'FAK_PY_SITE', 'AK':'KIN_LYS KIN_HRD KIN_DFG',
              'BD':'SRC_SH2 SRC_SH3', 'BK':'KIN_LYS KIN_HRD KIN_DFG'},
    'OT038': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'FAK_FERM_KIN_FAT'},
    'OT041': {'AD':'FAK_FAT', 'BD':'PAX_LD', 'BS':'PAX_LD'},
    'OT042': {'AD':'FAK_FAT', 'BD':'TLN_VBS'},
    'OT043': {'AD':'FAK_FAT', 'AS':'FAK_GRB2_PY', 'BD':'VCL_TAIL_ACTIN'},
    'OT049': {'AD':'GRB2_SH2 GRB2_SH3', 'BD':'@SHP_PTP_DOMAIN'},
    'OT050': {'AD':'GRB2_SH2', 'BD':'@SHC_PTB_SH2', 'BS':'SHC_PY'},
    'OT062': {'AD':'ILK_ANK', 'AS':'ILK_ANK', 'BD':'PINCH_LIM1', 'BS':'PINCH_LIM1'},
    'OT063': {'AD':'ILK_PSEUDOK', 'AS':'ILK_PSEUDOK', 'BD':'PARVIN_CH2', 'BS':'PARVIN_CH2'},
    'OT077': {'AD':'NCK_SH3_3'},
    'OT078': {'AD':'PINCH_LIM4', 'AS':'PINCH_LIM4', 'BD':'NCK_SH3_3', 'BS':'NCK_SH3_3'},
    'OT081': {'AD':'@PAK_CRIB', 'AK':'KIN_LYS KIN_HRD KIN_DFG', 'BD':'RHO_GTPASE', 'BK':'RHO_P_LOOP'},
    'OT086': {'AD':'PINCH_LIM1', 'AS':'PINCH_LIM1', 'BD':'PARVIN_CH2', 'BS':'PARVIN_CH2'},
    'OT091': {'AD':'PIPK_KIN', 'AS':'PIPK_TALIN_TAIL', 'BD':'TLN_FERM_F3', 'BS':'TLN_FERM_F3'},
    'OT115': {'BD':'ACTIN_FOLD'},
    'OT117': {'AD':'PAX_LD', 'AS':'PAX_LD', 'BD':'PARVIN_CH2'},
    'OT134': {'AD':'ITGB_TM_TAIL @BETA_TAIL', 'AS':'ITGB_NPXY_PROX ITGB_NXXY_DIST', 'BD':'@SHC_PTB_SH2'},
    'OT138': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'SRC_FAMILY_REG SRC_SH2 SRC_SH3 SRC_KIN'},
    'OT145': {'AD':'ITGB_TM_TAIL @BETA_TAIL', 'AS':'ITGB_SYK_SITE', 'BD':'SYK_SH2_TANDEM'},
    'OT147': {'AD':'ACTN_CH1_CH2', 'AS':'ACTN_CH1_CH2', 'BD':'ACTIN_FOLD'},
    'OT148': {'AD':'COFILIN_ADFH', 'BD':'ACTIN_FOLD'},
    'OT149': {'AD':'FILAMIN_ACTIN', 'AS':'FILAMIN_ACTIN', 'BD':'ACTIN_FOLD'},
    'OT150': {'AD':'@PROFILIN_FOLD', 'AS':'PROFILIN_ACTIN', 'BD':'ACTIN_FOLD'},
    'OT151': {'AD':'@TALIN_ABS_COMPONENT', 'BD':'ACTIN_FOLD'},
    'OT152': {'AD':'VCL_TAIL_ACTIN', 'AS':'VCL_TAIL_ACTIN', 'BD':'ACTIN_FOLD'},
    'OT153': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'ACTN_CH1_CH2'},
    'OT156': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'FILAMIN_ACTIN'},
    'OT157': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'ITGB_BETA_I ITGB_TM_TAIL @BETA_TAIL'},
    'OT158': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'PAX_LD PAX_LIM'},
    'OT159': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'TLN_FERM_F3 TLN_VBS', 'BS':'TLN_CALPAIN_SITE'},
    'OT160': {'AD':'CALPAIN_CYS', 'AK':'CALPAIN_CYS', 'BD':'VCL_HEAD VCL_TAIL_ACTIN'},
    'OT162': {'AD':'ITGB_TM_TAIL @BETA_TAIL', 'AS':'ITGB_ST'},
    'OT163': {'AD':'ITGA_FG_GAP ITGA_TM @ALPHA_TAIL', 'AS':'ITGA_GFFKR',
              'BD':'ITGB_BETA_I ITGB_TM_TAIL @BETA_TAIL'},
    'OT164': {'AD':'ITGA_TM @ALPHA_TAIL'},
    'OT166': {'AD':'ITGA_TM @ALPHA_TAIL', 'BD':'@TETRASPANIN_TOPOLOGY @TETRASPANIN_FOLD'},
    'OT167': {'AD':'ITGB_TM_TAIL @BETA_TAIL', 'AS':'ITGB_NXXY_DIST ITGB_ST',
              'BD':'KINDLIN_FERM', 'BS':'KINDLIN_FERM'},
    'OT169': {'AD':'ITGB_TM_TAIL @BETA_TAIL', 'AS':'ITGB_NPXY_PROX',
              'BD':'TLN_FERM_F3', 'BS':'TLN_FERM_F3'},
    'OT170': {'AD':'ITGB_BETA_I ITGB_TM_TAIL @BETA_TAIL', 'BD':'@TETRASPANIN_TOPOLOGY @TETRASPANIN_FOLD'},
    'OT173': {'AD':'PAX_LD', 'AS':'PAX_LD', 'BD':'VCL_TAIL_ACTIN'},
    'OT174': {'AD':'TLN_VBS', 'AS':'TLN_VBS', 'BD':'VCL_HEAD', 'BS':'VCL_HEAD'},
}

# Exact observed architecture components, not inferred interfaces. Names are
# taken from the reviewed Pfam/CDD architecture fields of the current cohort.
# A matched component only supports part of a compound requirement.
ARCH_MODELS = {
    '@SHP_PTP_DOMAIN': {'PF00102','PTPc','Y_phosphatase'},
    '@SHC_PTB_SH2': {'PF00640','PTB_Shc','SH2_SHC','PF00017'},
    '@PAK_CRIB': {'PF00786','CRIB_PAK_like','PBD'},
    '@PROFILIN_FOLD': {'PF00235'},
    '@TALIN_ABS_COMPONENT': {'PF01608','I_LWEQ'},
    '@TETRASPANIN_FOLD': {'PF00335','tetraspanin_LEL'},
    'ITGA_FG_GAP': {'PF01839','Int_alpha','FG-GAP'},
    'ITGB_BETA_I': {'PF00362','Integrin_beta'},
    'FAK_FAT': {'PF03623','Focal_AT'},
    'PINCH_LIM1': {'LIM1_PINCH'},
    'PINCH_LIM4': {'LIM4_PINCH'},
    'PARVIN_CH2': {'CH_PARV_rpt2'},
    'TLN_FERM_F3': {'FERM_C_Talin','PF02174'},
    'GRB2_SH2': {'SH2_Grb2_like'},
    'ILK_PSEUDOK': {'PK_ILK'},
    'ACTIN_FOLD': {'ACTIN','PF00022'},
}

# Specific reference paralog/isoform scope. A family call alone does not
# satisfy these gates. Match only explicitly resolved reviewed names.
SUBTYPE_SCOPE = {
    'OT001': {'B':r'\bADAM[ -]?12\b'}, 'OT002': {'B':r'\bADAM[ -]?12\b'},
    'OT049': {'B':r'\b(?:SHP[ -]?2|PTPN11)\b'},
    'OT077': {'A':r'\bNCK[ -]?[12]\b','B':r'\b(?:PAK[ -]?[123]|group[ -]?I)[ -]?\b'},
    'OT078': {'B':r'\bNCK[ -]?2\b'},
    'OT081': {'B':r'\b(?:RAC[ -]?[123]?|CDC42)\b'},
    'OT091': {'A':r'\b(?:PIP5K1C|PIPKI[ -]?(?:gamma|γ))\b'},
    'OT115': {'A':r'\b(?:PARVA|PARVB|alpha[ -]parvin|beta[ -]parvin)\b'},
    'OT117': {'B':r'\b(?:PARVA|PARVB|alpha[ -]parvin|beta[ -]parvin)\b'},
    'OT164': {'A':r'\b(?:ITGA4|integrin[ -]alpha[ -]?4)\b'},
    'OT166': {'A':r'\b(?:ITGA[36]|integrin[ -]alpha[ -]?[36])\b','B':r'\bCD151\b'},
    'OT170': {'B':r'\bCD151\b'},
}

# Require these mechanism-relevant components on the exact endpoints before
# a partially supported pair enters the default displayed network. A support
# signal somewhere else in the same OG is irrelevant to this decision.
CORE_DEFAULT = {
    'OT027':{'A':('FAK_GRB2_PY',),'B':('GRB2_SH2',)},
    'OT035':{'A':('FAK_PY_SITE',),'B':('SRC_SH2',)},
    'OT041':{'A':('FAK_FAT',),'B':('PAX_LD',)},
    'OT062':{'A':('ILK_ANK',),'B':('PINCH_LIM1',)},
    'OT063':{'A':('ILK_PSEUDOK',),'B':('PARVIN_CH2',)},
    'OT078':{'A':('PINCH_LIM4',),'B':('NCK_SH3_3',)},
    'OT091':{'A':('PIPK_TALIN_TAIL',),'B':('TLN_FERM_F3',)},
    'OT163':{'A':('ITGA_FG_GAP','@ALPHA_TAIL'),'B':('ITGB_BETA_I','@BETA_TAIL')},
    'OT167':{'A':('ITGB_NXXY_DIST','ITGB_ST'),'B':('KINDLIN_FERM',)},
    'OT169':{'A':('ITGB_NPXY_PROX',),'B':('TLN_FERM_F3',)},
    'OT173':{'A':('PAX_LD',),'B':('VCL_TAIL_ACTIN',)},
    'OT174':{'A':('TLN_VBS',),'B':('VCL_HEAD',)},
}

# Only the mechanistically corresponding ET observations are used, keyed by
# both exact candidate IDs and ET template. No numerical scores are imported.
ET = {'OT027':'ET037', 'OT035':'ET012', 'OT041':'ET013', 'OT062':'ET007',
      'OT063':'ET008', 'OT078':'ET009', 'OT145':'ET011', 'OT152':'ET005',
      'OT163':'ET001', 'OT167':'ET003', 'OT169':'ET002', 'OT173':'ET015', 'OT174':'ET004'}

# Reviewed labels of the actual supplied cohort. Partial/alternate forms are
# explicit, so no substring-based promotion or blanket assignment by OG occurs.
FAMILIES = {
    'ADAM_like': ('ADAM/adamalysin-family disintegrin metalloprotease',),
    'AKT_like': ('AKT/PKB-family serine/threonine kinase', 'AKT/PKB-family kinase with C-terminal PICOT-like glutaredoxin domain'),
    'Abl_family': ('Abl-family non-receptor tyrosine kinase',),
    'FAK': ('FAK/PTK2-family focal-adhesion tyrosine kinase',),
    'Grb2': ('Grb2-family SH2/SH3 adaptor',),
    'ILK': ('Integrin-linked kinase, ILK, pseudokinase family',),
    'MAPK_like': ('ERK1/2-like MAP kinase family',),
    'Nck': ('NCK',), 'PAK_like': ('PAK-like',),
    'PINCH_like': ('PINCH-family five-LIM focal-adhesion adaptor', 'PINCH'),
    'PIP5K_like': ('Type-I phosphatidylinositol-4-phosphate 5-kinase',),
    'PKA_like': ('PKA catalytic-subunit-like kinase',), 'PKC_like': ('PKC-like',),
    'PTEN_like': ('PTEN-family phosphoinositide phosphatase',),
    'Parvin_like': ('Parvin family', 'Parvin-related protein with N-terminal ClpP-like region'),
    'Ras_GTPase_like': ('H/N/K-Ras-like small GTPase',), 'Rho_GTPase_like': ('Rho-family small GTPase',),
    'SHP_PTPN6_11_like': ('SHP/PTPN6/11-like',), 'Shc': ('Shc-family adaptor protein',),
    'Src': ('Src-family non-receptor tyrosine kinase',), 'Syk': ('Syk/ZAP70-family tyrosine kinase',),
    'actin_conventional': ('Actin (conventional)',), 'alpha_actinin': ('Alpha-actinin family',),
    'calpain_like': ('C2-domain-containing noncanonical calpain', 'Classical PEF-containing calpain family',
                    'Calpain-A/B-like PEF-containing calpain family', 'Calpain-family cysteine protease'),
    'cofilin': ('ADF/cofilin-family actin-remodelling protein', 'ADF/cofilin-family actin-depolymerizing factor'),
    'coronin_like': ('Coronin-like',),
    'cytohesin_like': ('Cytohesin/GRP1-like Sec7–PH ARF-GEF', 'Cytohesin-like ARF-GEF with an unusual C-terminal LYRM-like extension'),
    'filamin': ('Filamin',), 'integrin_alpha': ('Integrin alpha',), 'integrin_beta': ('Integrin beta',),
    'kindlin': ('Kindlin-family integrin-associated adaptor',),
    'paxillin_like': ('Leupaxin/paxillin-like four-LIM focal-adhesion scaffold',),
    'profilin': ('Profilin',), 'talin': ('Talin',), 'tetraspanin_like': ('Tetraspanin',),
    'vinculin': ('Vinculin',), 'zyxin_ajuba_like': ('Ajuba-family three-LIM scaffold',),
}
PARTIAL = {
    'FAK': ('Incomplete FAK/PTK2-family focal-adhesion tyrosine kinase',),
    'Grb2': ('Incomplete Grb2-family adaptor protein',),
    'PKA_like': ('PKA/PRKX-like catalytic kinase, subtype unresolved',),
    'Parvin_like': ('Incomplete parvin-family candidate',),
    'Src': ('Src-family kinase regulatory-region fragment',),
    'integrin_alpha': ('Integrin alpha-like segment (Ig3)',),
    'kindlin': ('Incomplete kindlin-family candidate', 'FERM–PH protein, possible incomplete kindlin'),
}
CONFLICTS = {'paxillin_like': ('ZASP52-domain protein (LIM-less; ZASP-family-like)',),
             'actin_conventional': ('Actin-related', 'Actin-related family', 'Actin-related/H2C2-containing protein')}

LEGACY_NODE = ['identifier','Family','species','member_count','species_count','member_ids','annotation',
               'layer','grades','node','Supported protein names','Adhesome tier','Functional branch',
               'Functional module or role','Classification confidence','Supported members']
LEGACY_EDGE = ['node1_string_id','node2_string_id','source_family','target_family','reference_source_family',
               'reference_target_family','shared_species','shared_species_count','evidence','relation','effects',
               'reference_pairs','reference_rows','PMIDs','sources','reference_symbols','source_candidates',
               'target_candidates','source_protein_names','target_protein_names']
NODE_FIELDS = LEGACY_NODE + ['projected_reference_families','reference_transfer_status','orthogroup_compatibility_status',
              'candidate_compatibility_counts','node_requirements_json','membership_audit_json','candidate_evidence_json',
              'reference_symbols','source_contract_sha256','source_contract_json','schema_version']
EDGE_FIELDS = LEGACY_EDGE + ['relationship_id','template_id','template_orientation','endpoint_A_orthogroup','endpoint_B_orthogroup',
              'curation_status','mechanism','mechanism_type','direction_caution','reference_relationships_json',
              'reference_source_candidates','reference_target_candidates','reference_shared_species','orthogroup_shared_species',
              'orthogroup_shared_species_count','compatibility_status','default_network_eligible','compatible_species',
              'compatibility_counts_json','mechanistic_alternatives_json','requirement_definitions_json',
              'candidate_requirement_observations_json','species_pair_compatibility_json','source_contract_sha256','source_contract_json','schema_version']


def j(value):
    return json.dumps(value, ensure_ascii=False, separators=(',', ':'), sort_keys=True)


def digest(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def table(path):
    with path.open('r', encoding='utf-8-sig', newline='') as handle:
        reader=csv.DictReader(handle, delimiter='\t' if path.suffix=='.tsv' else ',')
        if not reader.fieldnames or len(reader.fieldnames)!=len(set(reader.fieldnames)):
            raise ValueError(f'Invalid headers: {path}')
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f'Invalid row {reader.line_num}: {path}')
            yield row


def workbook(path):
    book=load_workbook(path, read_only=True, data_only=True)
    try:
        stream=book.active.values
        header=next(stream)
        return [dict(zip(header,row)) for row in stream if any(v is not None for v in row)]
    finally:
        book.close()


def unique(rows, key):
    result={}
    for row in rows:
        identity=tuple(row[k] for k in key) if isinstance(key,tuple) else row[key]
        if identity in result:
            raise ValueError(f'Duplicate key {identity}')
        result[identity]=row
    return result


def fasta(path):
    records={};key=None;parts=[]
    with path.open(encoding='utf-8-sig') as handle:
        for line in handle:
            if line.startswith('>'):
                if key is not None:records[key]=''.join(parts).upper()
                key=line[1:].split()[0];parts=[]
                if key in records:raise ValueError(f'Duplicate FASTA ID {key}')
            elif line.strip():parts.append(line.strip())
    if key is not None:records[key]=''.join(parts).upper()
    return records


def topology(path, sequences, candidates):
    result={}
    if path is None:
        return result
    with path.open(encoding='utf-8-sig') as handle:
        stream=(line.strip() for line in handle if line.strip())
        for head in stream:
            if not head.startswith('>'):raise ValueError('Invalid 3line header')
            sequence,states=next(stream,''),next(stream,'')
            if not sequence or not states:raise ValueError('Incomplete topology record: '+head)
            protein=head[1:].split()[0]
            if protein not in candidates:continue
            if protein in result or sequence.upper()!=sequences[protein] or len(states)!=len(sequence):
                raise ValueError('Topology identity mismatch: '+protein)
            if set(states)-set('IOMSBX'):raise ValueError('Unrecognized topology state: '+protein)
            spans=[(m.start()+1,m.end()) for m in re.finditer('M+',states)]
            result[protein]={'source':'deeptmhmm_predicted_topologies.3line','sequence_verified':True,
                'prediction':head.partition('|')[2].strip(),'tm_spans':spans,
                'states':states,'N_terminal':states[0],'C_terminal':states[-1],
                'extracellular_intervals':[(m.start()+1,m.end()) for m in re.finditer('O+',states)]}
    return result


def valid_locus(seq,start,end,peptide=None):
    try:a,b=int(start),int(end)
    except (TypeError,ValueError):return False
    return 1<=a<=b<=len(seq) and (not peptide or seq[a-1:b]==str(peptide).upper())


def state_aggregate(states):
    values=[s for s in states if s!=N]
    if not values:return N
    if I in values:return I
    if M in values:return M
    if all(s==C for s in values):return C
    if any(s in (C,P) for s in values):return P
    return U


def alternative_state(states):
    if C in states:return C
    if P in states:return P
    if U in states:return U
    if M in states:return M
    if I in states:return I
    return N


def ref_key(s):
    return re.sub(r'[^a-z0-9]+','',str(s).casefold())


def identity(row, family):
    label = row['putative_audited_family']
    if row.get('Classification_replay_status') == 'SOURCE_NEGATIVE_EXCLUDED' or row.get('final_assignment_role') == 'alternate_family':
        return I, 'Excluded or independently assigned alternate family'
    if family_key(label) in {family_key(x) for x in CONFLICTS.get(family, ())}:
        return I, 'Reviewed incompatible molecular family'
    if family_key(label) in {family_key(x) for x in PARTIAL.get(family, ())}:
        return P, 'Reviewed incomplete family-associated candidate'
    keys = {family_key(family), *(family_key(x) for x in FAMILIES.get(family, ()))}
    # A portable alias or reviewed architectural umbrella can establish
    # correspondence only when it preserves the scope of the actual assignment.
    keys.update(row.get('_reference_aliases', {}).get(family_key(family), ()))
    terms = [row.get('putative_audited_family'), row.get('Reference_family_for_tier')]
    scope = row.get('final_annotation_scope', '')
    accepted = row.get('Classification_replay_status') in {
        'PROVISIONAL_ARCHITECTURE_SUPPORTED_TIER', 'AUDITED_DEFAULT_REPLAY',
        'AUDITED_OVERRIDE_REPLAY', 'EXPLICIT_REVIEWED_ASSIGNMENT'}
    reviewed = accepted or scope in {'specific_family','broad_family','divergent_family','architecture_family_candidate','fragment_candidate'}
    if reviewed and any(family_key(term) in keys for term in terms if term):
        return (P if scope in {'fragment_candidate','architecture_family_candidate'} else C,
                'Current architecture-reviewed family correspondence; subtype assessed separately')
    if reviewed and family_key(row.get('architecture_family_umbrella')) in keys:
        return P, 'Current architecture umbrella correspondence; specific identity unresolved'
    return U, 'Reference family identity unresolved for this candidate'


def compact_hit(row,seq):
    if str(row.get('sequence_verified','')).lower()!='true' or not valid_locus(seq,row.get('start'),row.get('end')):
        return None
    return {k:row[k] for k in ('accession','name','start','end','hit_type','incomplete','source','source_line') if k in row}


def existing_evidence(args,candidates,sequences,active,contract):
    raw=defaultdict(list);evo=defaultdict(list);domain=defaultdict(dict);verified=defaultdict(list);pair=defaultdict(list)
    subset=fasta(args.evidence_fasta) if args.evidence_fasta else {}
    if any(sequences.get(pid)!=seq for pid,seq in subset.items() if pid in active):
        raise ValueError('Saved evidence FASTA differs from current candidate FASTA')
    for source in (args.cdd,args.catalytic,args.evolutionary):
        if source and not args.evidence_fasta:
            raise ValueError('Saved domain/catalytic/evolutionary observations require --evidence-fasta')
    for line,row in enumerate(table(args.cdd) if args.cdd else (),2):
        pid=row.get('protein_id') or row.get('sequence_id')
        if pid not in active or pid not in subset:continue
        row=dict(row)
        row.setdefault('name',row.get('short_name',''))
        row.setdefault('sequence_verified','true')
        row.setdefault('hit_type',row.get('hit_category',''))
        hit=compact_hit(row,sequences[pid])
        # Retain curated specific domains as raw observations. Other CDD hits
        # remain accessible through the consolidated architecture and source file.
        if hit and row['hit_type'].lower() in ('specific','specific hit'):
            key=(row['accession'],row['start'],row['end'])
            domain[pid][key]=hit|{'record':line}
    for line,row in enumerate(table(args.catalytic) if args.catalytic else (),2):
        pid=row['protein_id']
        if pid not in active or pid not in subset:continue
        hits=[hit for d in json.loads(row['matched_domains'] or '[]') if (hit:=compact_hit(d,sequences[pid]))]
        obs={k:row[k] for k in ('feature','evaluation_status','detection','evaluation_reason','evidence_scope',
                'context_status','domain_screen_status','catalytic_signature_status','pending_requirements')}
        obs.update(source='domain_catalytic_assessment.tsv',record=line,domains=hits)
        if row['residues'] and valid_locus(sequences[pid],row['start'],row['end'],row['residues']):
            obs['locus']=[int(row['start']),int(row['end']),row['residues']]
        raw[pid,row['rule_id']].append(obs)
    for number,row in enumerate(json.loads(args.evolutionary.read_text(encoding='utf-8-sig')) if args.evolutionary else (),1):
        pid=row['protein_id']
        if pid not in active or pid not in subset:continue
        seq=sequences[pid]
        if row['provenance'].get('sequence_sha256')!=hashlib.sha256(seq.encode()).hexdigest():
            raise ValueError('Evolutionary evidence sequence mismatch '+pid)
        obs={k:row.get(k) for k in ('variant_id','evaluation_status','context_checks','motif_conservation_status','domain_or_topology_region')}
        obs.update(source='evolutionary_observations.json',record=number)
        if row.get('matched_sequence') and valid_locus(seq,row['start_aa'],row['end_aa'],row['matched_sequence']):
            obs['locus']=[int(row['start_aa']),int(row['end_aa']),row['matched_sequence']]
        evo[pid,row['parent_rule_id']].append(obs)
    if not args.ledger:
        return raw,evo,domain,verified,pair
    edges=unique(table(args.post_analysis/'proposed_edge_library.csv'),'Edge_ID')
    with args.ledger.open(encoding='utf-8') as handle:
        for line in handle:
            entry=json.loads(line);kind=entry['record_type']
            if kind=='node_score':
                pid=entry['protein_id']
                if pid not in active:continue
                for site in entry.get('motif_loci',[]):
                    if valid_locus(sequences[pid],site.get('start'),site.get('end'),site.get('peptide')):
                        verified[pid,site['rule']].append({'source':'requirement_assessment_ledger.jsonl',
                            'record_id':entry['record_id'],'observation_state':site['state'],
                            'locus':[site['start'],site['end'],site['peptide']]})
            elif kind=='endpoint_requirement':
                row=entry['assessment'];pid=row['protein_id']
                if pid not in active:continue
                for locus in json.loads(row.get('motif_loci') or '[]'):
                    if valid_locus(sequences[pid],locus.get('start'),locus.get('end'),locus.get('peptide')):
                        verified[pid,row['Requirement']].append({'source':'requirement_assessment_ledger.jsonl',
                            'record_id':entry['record_id'],'observation_state':locus['state'],
                            'locus':[locus['start'],locus['end'],locus['peptide']]})
            elif kind=='pair_requirement':
                row=entry['assessment'];edge=edges[row['Edge_ID']]
                a,b=edge['Source_protein_id'],edge['Target_protein_id']
                if a not in active or b not in active:continue
                if candidates[a]['Specie']!=candidates[b]['Specie']:raise ValueError('Cross-species pair evidence')
                pair[edge['Template_ID'],a,b].append({'source':'requirement_assessment_ledger.jsonl',
                    'record_id':entry['record_id'],'observed_requirement':row['Requirement'],
                    'observation_state':row['feature_state']})
    return raw,evo,domain,verified,pair


def topo_rule(protein,rule,topologies):
    info=topologies.get(protein)
    if not info:return U,{'reason':'No sequence-verified topology prediction'}
    states=info['states'];spans=info['tm_spans'];expected=4 if rule=='@TETRASPANIN_TOPOLOGY' else 1
    if 'X' in states:return U,{'reason':'Topology contains uncertain residue states'}
    # A secretory signal peptide is not counted as a retained membrane span.
    # Compare predicted topology to the specific reference mechanism only.
    orientation=states.endswith('I') and (expected==4 or 'O' in states[:spans[0][0]-1] if spans else False)
    observed={'source':info['source'],'tm_spans':spans,'N_terminal':states[0],'C_terminal':states[-1],
              'prediction':info['prediction'],'sequence_verified':True}
    if len(spans)!=expected or not orientation:
        return I,observed|{'reason':'Predicted topology conflicts with required membrane configuration for this route'}
    if rule in ('@ALPHA_TAIL','@BETA_TAIL'):
        return C,observed|{'reason':'Required single transmembrane span and cytoplasmic C-terminal region recovered'}
    return P,observed|{'reason':'Membrane topology compatible; subtype-specific extracellular or tail interface unresolved'}


def rule_state(pid,rule,evidence,topologies):
    if rule.startswith('@') and rule not in ARCH_MODELS:
        state,obs=topo_rule(pid,rule,topologies)
        return {'rule':rule,'state':state,'observations':[obs]}
    raw,evo,domain,verified,_,candidates,_=evidence
    raw_rows=raw.get((pid,rule),[]);evo_rows=evo.get((pid,rule),[]);loci=verified.get((pid,rule),[])
    observations=raw_rows+evo_rows+loci
    positive=[]
    for obs in raw_rows:
        status=obs['evaluation_status'].lower();pending=json.loads(obs['pending_requirements'] or '[]')
        if status=='supported' and not pending and (obs.get('domains') or obs.get('locus') or obs['detection']=='topology_support'):
            positive.append(C)
        elif status in ('supported','partial_support') and (obs.get('domains') or obs.get('locus') or obs['detection'] in ('topology_support','region_support')):
            positive.append(P)
    for obs in evo_rows:
        if obs.get('locus') and obs['evaluation_status'] in ('PRESCREEN_ONLY','CONTEXT_SUPPORTED','ALTERNATIVE_SUPPORTED'):
            gates=obs.get('context_checks',{})
            if not any(value=='fail' for value in gates.values()):
                positive.append(P)
    for obs in loci:
        if obs['observation_state'] in ('CONTEXT_SUPPORTED','ALTERNATIVE_SUPPORTED','context_supported_endpoint_feature','mapped_prescreen_context_pending','SEQUENCE_PRESCREEN'):
            positive.append(P)
    models={name.casefold() for name in ARCH_MODELS.get(rule,())}
    if models:
        row=candidates[pid];length=int(float(row['length']));matched=[]
        for hit in domain.get(pid,{}).values():
            if {str(hit.get('accession','')).casefold(),str(hit.get('name','')).casefold()} & models:
                matched.append({'field':'sequence_verified_CDD_hit','model':hit.get('accession'),'start':int(hit['start']),'end':int(hit['end'])})
        for field in ('Pfam_architecture','NCBI_CDD_architecture'):
            for token in row.get(field,'').split(';'):
                match=re.fullmatch(r'\s*([^:]+):(\d+)-(\d+)\s*',token)
                if match and match[1].strip().casefold() in models and 1<=int(match[2])<=int(match[3])<=length:
                    matched.append({'field':field,'model':match[1].strip(),'start':int(match[2]),'end':int(match[3])})
        if matched:
            positive.append(P)
            observations=observations+[{'source':'classified_candidate_library.tsv','observation_state':'OBSERVED_ARCHITECTURE_COMPONENT',
                                       'components':matched,'unresolved':'Specific interface/ordinal/subtype requires appropriate evidence'}]
    # A rejected sequence pattern/locus is not proof that the whole protein
    # lacks a homologous interface. Explicit topology and identity conflicts
    # are handled independently. Non-recovery remains visible in observations.
    state=C if C in positive else P if positive else U
    return {'rule':rule,'state':state,'observations':observations}


def requirements(template,ledger):
    tid=template['Template ID'];rows=[]
    fieldmap={'FUNCTIONAL_DOMAIN':'D','FUNCTIONAL_SEQUENCE':'S','CATALYTIC_MOTIF':'K','PAIR_COMPATIBILITY':'PAIR'}
    for row in ledger:
        if row['Template ID']!=tid:continue
        endpoint=row['Endpoint'];code=fieldmap[row['Feature type']]
        rows.append({'requirement_id':f'{tid}:{endpoint}:{row["Feature type"]}', 'endpoint':endpoint,
                     'kind':row['Feature type'],'requirement':str(row['Requirement']),
                     'applicability':str(row['Applicability']),'reference_url':str(row['Reference URL'] or '').strip(),
                     'source_observation_state':row['Observation state'],'code':endpoint+code if endpoint!='PAIR' else 'PAIR'})
    if len({r['requirement_id'] for r in rows})!=len(rows):raise ValueError('Duplicate requirement identities '+tid)
    if str(template['Curation status']).startswith('Hold') and not rows:return []
    for side in ('A','B'):
        text=str(template[f'{side} catalytic motif'] or '')
        if text.startswith('N/A') and not any(r['code']==side+'K' for r in rows):
            rows.append({'requirement_id':f'{tid}:{side}:CATALYTIC_MOTIF','endpoint':side,
                         'kind':'CATALYTIC_MOTIF','requirement':text,'applicability':'Not applicable',
                         'reference_url':'','source_observation_state':'NOT_APPLICABLE','code':side+'K'})
    return rows


def branches(tid,template):
    # Alternatives have separate applicability and independent outcomes.
    specific={
        'OT002':[('SH3_DOCKING',{'AD':'SRC_SH3','AK':None}),('CONDITIONAL_PHOSPHORYLATION',{'AD':'SRC_KIN','AS':'','AK':'KIN_LYS KIN_HRD KIN_DFG'})],
        'OT035':[('SH2_DOCKING',{'BD':'SRC_SH2','AK':None,'BK':None}),('CONDITIONAL_PHOSPHORYLATION',{'BD':'SRC_KIN','BK':'KIN_LYS KIN_HRD KIN_DFG'})],
        'OT049':[('PHOSPHO_DOCKING',{'AD':'GRB2_SH2'}),('NONCANONICAL_DOCKING',{'AD':'GRB2_SH3'})],
        'OT081':[('GTP_DEPENDENT_BINDING',{'AK':None,'BK':None}),('CONDITIONAL_KINASE_REGULATION',{})],
        'OT134':[('PTB_RECOGNITION',{'AS':'ITGB_NPXY_PROX ITGB_NXXY_DIST'}),('PROXIMAL_PHOSPHOTYROSINE_RECOGNITION',{'AS':'ITGB_NPXY_PROX'})],
        'OT166':[('CD151_ALPHA3_ALPHA6',{}),('TSPAN1_MECHANISM_UNRESOLVED',{})],
        'OT170':[('ALPHA_MEDIATED_ASSOCIATION',{}),('DIRECT_MECHANISM_UNRESOLVED',{})],
    }
    return specific.get(tid,[('REFERENCE_MECHANISM',{})])


def mechanism_type(template,branch):
    description=str(template['Mechanism branch (proposed)']).casefold()
    if str(template['Curation status']).startswith('Hold') or 'UNRESOLVED' in branch:return M
    if 'PHOSPHORYLATION' in branch or 'REGULATION' in branch or 'proteolysis' in description:
        return 'CATALYTIC_REGULATION'
    if 'complex' in description or 'lateral membrane association' in description:return 'COMPLEX_ASSOCIATION'
    if 'heterodimer' in description:return 'COMPLEX_ASSEMBLY'
    if 'direct' in description or 'SH3_DOCKING'==branch or 'SH2_DOCKING'==branch:return 'DIRECT_BINDING_HYPOTHESIS'
    if 'pathway' in description or 'indirect' in description:return 'INDIRECT_PATHWAY_RELATIONSHIP'
    return 'BINDING_MECHANISM_REVIEW'


def endpoint(pid,family,side,defs,template,branch,evidence,topologies,candidates):
    tid=template['Template ID'];name,overrides=branch
    ident,reason=identity(candidates[pid],family)
    result={'protein_id':pid,'family_identity_status':ident,'identity_reason':reason,'requirements':{}}
    if 'UNRESOLVED' in name or str(template['Curation status']).startswith('Hold'):
        result.update(status=M,feature_support=False);return result
    for req in defs:
        if req['endpoint']!=side:continue
        code=req['code'];selected=overrides[code] if code in overrides else RULES.get(tid,{}).get(code,'')
        if req['applicability']=='Not applicable' or selected is None:
            assessment={'state':N,'reason':'Not applicable to this mechanism branch','rules':[]}
        else:
            tested=[rule_state(pid,rule,evidence,topologies) for rule in selected.split()]
            status=state_aggregate([r['state'] for r in tested]) if tested else U
            # The requirement text is often more specific than the available
            # component evaluator (e.g. FAT groove or a particular LIM ordinal).
            # Full support only for the exact tail-topology requirement.
            if status==C and not (code.endswith('D') and tested and all(r['rule'] in ('@BETA_TAIL','ITGB_TM_TAIL') for r in tested)):
                status=P
            assessment={'state':status,'rules':[{k:r[k] for k in ('rule','state')} for r in tested],
                        'reason':'Scope-matched component evidence; unresolved details retained' if tested else 'No scope-matched evaluator for this requirement'}
            if name=='PROXIMAL_PHOSPHOTYROSINE_RECOGNITION' and code=='AS':
                loci=[obs['locus'] for obs in evidence[1].get((pid,'ITGB_NPXY_PROX'),[]) if obs.get('locus') and
                      obs.get('evaluation_status')=='PRESCREEN_ONLY' and obs.get('context_checks',{}).get('region')=='pass']
                if loci and all(locus[2].endswith('F') for locus in loci):
                    assessment.update(state=I,reason='Verified proximal recognition loci end in F, which cannot supply the specified phosphotyrosine at that locus',loci=loci)
        result['requirements'][req['requirement_id']]=assessment
    values=[x['state'] for x in result['requirements'].values()]
    status=I if ident==I else state_aggregate(values) if values else U
    if status==N:status=U
    if ident in (P,U) and status==C:status=P
    subtype=SUBTYPE_SCOPE.get(tid,{}).get(side)
    if subtype:
        row=candidates[pid];label=row.get('protein_name','')+' '+row['putative_audited_family']
        resolved=row.get('subtype_supported_identity_level','').casefold()=='specific subfamily resolved'
        matched=bool(resolved and re.search(subtype,label,flags=re.I))
        result['reference_subtype_gate']={'state':C if matched else U,'reviewed_name':row.get('protein_name',''),
             'basis':'Explicit resolved subtype name required for this reference mechanism'}
    else:result['reference_subtype_gate']={'state':N}
    required=CORE_DEFAULT.get(tid,{}).get(side,())
    supported={rule['rule'] for assessment in result['requirements'].values() for rule in assessment['rules'] if rule['state'] in (C,P)}
    result.update(status=status,feature_support=any(x in (C,P) for x in values),
                  core_components_supported=all(rule in supported for rule in required),
                  unresolved_core_components=sorted(set(required)-supported))
    return result


def pair_state(tid,branch,a,b,evidence,topologies):
    if 'UNRESOLVED' in branch:return M,[]
    observations=[];et=ET.get(tid)
    # The phosphorylation branch requires different inputs from the docking
    # branch, so a docking observation cannot be transferred to phosphorylation.
    if et and branch in ('REFERENCE_MECHANISM','SH2_DOCKING'):
        observations=evidence[4].get((et,a,b),[])+evidence[4].get((et,b,a),[])
    if any(o['observation_state'] in ('CONTEXT_SUPPORTED','ALTERNATIVE_SUPPORTED','COMPONENT_SUPPORT','OBSERVED_COMPONENT','PARTIAL_SUPPORT','SEQUENCE_PRESCREEN') for o in observations):
        return P,observations
    if tid in ('OT043','OT086','OT170'):
        scaffold={'OT043':'paxillin_like','OT086':'ILK','OT170':'integrin_alpha'}[tid]
        species=evidence[5][a]['Specie'];available=evidence[6].get((species,scaffold),[])
        if available:
            observations=observations+[{'source':'same-species reviewed candidate and exact component observations',
                'observation_state':'SCAFFOLD_COMPONENTS_RECOVERED_OCCUPANCY_UNRESOLVED','scaffold_family':scaffold,'scaffold_candidates':available}]
            return P,observations
        return U,observations
    if tid in ('OT163','OT166'):
        first=topologies.get(a);second=topologies.get(b)
        if first and second and first['tm_spans'] and second['tm_spans']:
            observations=observations+[{'source':'sequence-verified DeepTMHMM predictions','observation_state':'COMPLEMENTARY_MEMBRANE_CONTEXT_PENDING_SUBTYPE_AND_INTERFACE'}]
            return P,observations
    return U,observations


def evaluate_pair(tid,branch,a,b,left,right,evidence,topologies):
    if left['status']==M or right['status']==M:return {'state':M,'pair_state':M,'eligible':False,'observations':[]}
    pair,obs=pair_state(tid,branch,a,b,evidence,topologies)
    if I in (left['status'],right['status'],pair):state=I
    else:
        state=state_aggregate([left['status'],right['status'],pair])
        if state==N:state=U
    # A default edge needs actual complementary evidence on both particular
    # endpoints. Ambiguous/incorrect family calls cannot enter this network
    # on the strength of unrelated domains or generic sequence patterns.
    reasons=[]
    if state not in (C,P):reasons.append('No compatibility-supported mechanism')
    if not (left['feature_support'] and right['feature_support']):reasons.append('Scope-matched evidence is missing on one or both endpoints')
    if left['family_identity_status'] not in (C,P) or right['family_identity_status'] not in (C,P):reasons.append('Reference family identity is unresolved or conflicting')
    if any(x['reference_subtype_gate']['state']==U for x in (left,right)):reasons.append('Required reference subtype unresolved')
    if not (left['core_components_supported'] and right['core_components_supported']):reasons.append('Mechanism-specific core components are unresolved')
    if tid in ('OT043','OT086','OT170') and not any(o.get('observation_state')=='SCAFFOLD_COMPONENTS_RECOVERED_OCCUPANCY_UNRESOLVED' for o in obs):
        reasons.append('Required same-species scaffold evidence unavailable')
    return {'state':state,'pair_state':pair,'eligible':not reasons,'observations':obs,'default_exclusion_reasons':reasons}


def public_topology(info):
    return {k:v for k,v in info.items() if k!='states'} if info else {'sequence_verified':False}


def join(values):
    return ' | '.join(sorted({str(v) for v in values if v not in ('',None)}))


def write_tsv(path,rows,fields):
    with path.open('w',encoding='utf-8',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(rows)


def read_reference_library(source):
    """Keep reference evidence independent of run-local orthogroup IDs."""
    templates = workbook(source/'Pair_templates.xlsx')
    by_family = defaultdict(list)
    family_names = {}
    for template in templates:
        fa, fb = (template['Role A family'],template['Role B family'])
        family_names.update({family_key(fa):fa, family_key(fb):fb})
        by_family[tuple(sorted((family_key(fa),family_key(fb))))].append(template)
    symbols = defaultdict(set)
    for row in table(source/'reference_symbol_family_crosswalk.csv'):
        family = row['candidate_family']
        key = family_key(family)
        family_names.setdefault(key,family)
        symbols[row['human_symbol'].strip()].add(key)
    interactions = defaultdict(list)
    unmatched = Counter()
    for line,row in enumerate(table(source/'template_interactions.csv'),2):
        left,right = symbols[row['Source'].strip()], symbols[row['Target'].strip()]
        if len(left)!=1 or len(right)!=1:
            unmatched['ambiguous_symbol' if len(left)>1 or len(right)>1 else 'unmapped_symbol']+=1
            continue
        key=tuple(sorted((next(iter(left)),next(iter(right)))))
        interactions[key].append(dict(row,source_row=line))
    relationships=[]
    for key, observations in sorted(interactions.items()):
        choices=[]
        covered=set()
        for template in by_family.get(key,[]):
            pairs={tuple(re.split(r'\s+[—–-]\s+',value.strip())) for value in str(template.get('Reference symbols') or '').split(';') if value.strip()}
            relation_types=set(json.loads(template.get('Input relations') or '{}'))
            matching=[row for row in observations if (row['Source'],row['Target']) in pairs and
                      (not relation_types or row['Type'] in relation_types)]
            if matching:
                choices.append((template,matching))
                covered.update(row['source_row'] for row in matching)
        remaining=[row for row in observations if row['source_row'] not in covered]
        if remaining:
            choices.append(({'Template ID':'OT_UNRESOLVED_'+hashlib.sha256(j(key).encode()).hexdigest()[:12],
                'Role A family':family_names[key[0]],'Role B family':family_names[key[1]],
                'Curation status':'Hold: reference mechanism requires review',
                'Mechanism branch (proposed)':'Unresolved reference relationship',
                'Pair-specific compatibility gate':'No curated mechanism for this family pair',
                'Curation note':'Original reference rows retained for review'},remaining))
        for template,matched_rows in choices:
            fa,fb=(template['Role A family'], template['Role B family'])
            mapped=[]
            for row in matched_rows:
                direct=family_key(fa) in symbols[row['Source'].strip()] and family_key(fb) in symbols[row['Target'].strip()]
                ra,rb=(row['Source'],row['Target']) if direct else (row['Target'],row['Source'])
                mapped.append(dict(row,reference_A_symbol=ra,reference_B_symbol=rb,
                                   original_row_orientation_relative_to_template='A→B' if direct else 'B→A'))
            relationships.append((template,mapped))
    return relationships, list(family_names.values()), dict(unmatched)


def resolve_evidence(args, checkpoint, contract):
    """Use only current, checksum-verified saved categorical observations."""
    network=checkpoint['stages']['network']
    if network.get('status')!='complete':
        raise ValueError('Post-analysis network stage is not complete')
    if digest(args.fasta) not in network.get('inputs',{}).values():
        raise ValueError('Candidate FASTA differs from the sealed post-analysis network input')
    for name in ('classified_candidate_library.tsv','proposed_edge_library.csv'):
        path=args.post_analysis/name
        if digest(path)!=network['outputs'].get(name):
            raise ValueError('Changed sealed post-analysis output: '+name)
        contract[str(path.resolve())]=digest(path)
    weighting=checkpoint['stages'].get('weighting',{})
    args.ledger=None
    metadata={}
    if weighting.get('status')=='complete':
        for name in ('assessment_metadata.json','requirement_assessment_ledger.jsonl'):
            path=args.post_analysis/name
            if digest(path)!=weighting['outputs'].get(name):
                raise ValueError('Changed sealed assessment output: '+name)
            contract[str(path.resolve())]=digest(path)
        metadata=json.loads((args.post_analysis/'assessment_metadata.json').read_text(encoding='utf-8-sig'))
        if metadata['inputs']['fasta']['sha256']!=digest(args.fasta):
            raise ValueError('Current candidate FASTA differs from completed assessment')
        args.ledger=args.post_analysis/'requirement_assessment_ledger.jsonl'
    defaults={'cdd':('cdd','domain_evidence.tsv'),'catalytic':('catalysis','domain_catalytic_assessment.tsv'),
              'evolutionary':('evolutionary','evolutionary_observations.json'),'topology':('topology','deeptmhmm_predicted_topologies.3line')}
    for key,(role,name) in defaults.items():
        explicit=getattr(args,key)
        saved=metadata.get('inputs',{}).get(role,{})
        path=explicit
        if path is None and args.evidence_dir and (args.evidence_dir/name).is_file():
            path=args.evidence_dir/name
        if path is None and saved.get('sha256') and Path(saved['path']).is_file():
            path=Path(saved['path'])
        if path is not None:
            checksum=digest(path)
            if args.ledger and saved.get('sha256') and checksum!=saved['sha256']:
                raise ValueError('Evidence differs from the sealed weighting stage: '+role)
            contract[str(path.resolve())]=checksum
        setattr(args,key,path)
    if args.evidence_fasta is None and args.evidence_dir and (args.evidence_dir/'candidates.faa').is_file():
        args.evidence_fasta=args.evidence_dir/'candidates.faa'
    saved_fasta=metadata.get('evidence_fasta',{})
    if args.evidence_fasta is None and saved_fasta.get('path') and Path(saved_fasta['path']).is_file():
        args.evidence_fasta=Path(saved_fasta['path'])
    # Weighting verifies raw evidence against its source sequence cohort before
    # writing the ledger. Standalone raw observations still need that FASTA.
    if args.evidence_fasta:
        checksum=digest(args.evidence_fasta)
        if saved_fasta.get('sha256') and checksum!=saved_fasta['sha256']:
            raise ValueError('Evidence FASTA differs from the sealed assessment source')
        contract[str(args.evidence_fasta.resolve())]=checksum
    elif args.ledger:
        args.cdd=args.catalytic=args.evolutionary=None


def main(args):
    source=args.reference_dir;out=args.out
    if args.max_candidate_pairs is not None and args.max_candidate_pairs < 1:
        raise ValueError('--max-candidate-pairs must be positive')
    if out.exists():
        raise ValueError('Choose a new consensus network output directory: '+str(out))
    checkpoint_path=args.post_analysis/'post_analysis_manifest.json'
    checkpoint=json.loads(checkpoint_path.read_text(encoding='utf-8-sig'))
    contract={str(checkpoint_path.resolve()):digest(checkpoint_path),str(args.fasta.resolve()):digest(args.fasta),
              str(Path(__file__).resolve()):digest(Path(__file__))}
    resolve_evidence(args,checkpoint,contract)
    # The reference panel contains families and mechanisms only. Its previous
    # OG numbers are never used as identifiers in the new target cohort.
    for name in ('Pair_templates.xlsx','Node_requirements.xlsx','Requirement_ledger.xlsx',
                 'template_interactions.csv','reference_symbol_family_crosswalk.csv'):
        path=source/name
        contract[str(path.resolve())]=digest(path)
    alias_config=ROOT/'config'
    for path in (alias_config/'post_analysis/portable_family_aliases.json',
                 alias_config/'annotation/family_identity_rules.json',alias_config/'annotation/architecture_family_profiles.json',
                 alias_config/'post_analysis/reference_registry.json',
                 Path(__file__).with_name('family_reconciliation.py')):
        contract[str(path.resolve())]=digest(path)
    aliases={family_key(k):{family_key(v) for v in matches} for k,matches in load_portable_aliases(alias_config).items()}
    rows=list(table(args.post_analysis/'classified_candidate_library.tsv'))
    if args.orthology:
        report_path,report=candidate_report(args.orthology)
        contract[str(report_path.resolve())]=digest(report_path)
    else:
        report=None
    reconcile_orthogroups(rows,report)
    species_aliases=json.loads((alias_config/'post_analysis/reference_registry.json').read_text(encoding='utf-8-sig')).get('species_aliases',{})
    rows=select_species(rows,args.species,species_aliases)
    candidates=unique(rows,'protein_id')
    sequences=fasta(args.fasta)
    if any(len(sequences.get(pid,''))!=int(float(row['length'])) for pid,row in candidates.items()):
        raise ValueError('Reviewed candidate sequence IDs or lengths differ from current FASTA')
    members=defaultdict(list)
    for pid,row in sorted(candidates.items()):
        row['_reference_aliases']=aliases
        if row['Orthology_Orthogroup']:
            members[row['Orthology_Orthogroup']].append(pid)
    relationships,reference_families,unmapped_reference_rows=read_reference_library(source)
    node_req=unique(workbook(source/'Node_requirements.xlsx'),'Reference family')
    ledger=workbook(source/'Requirement_ledger.xlsx')
    active={pid for group in members.values() for pid in group}
    topo=topology(args.topology,sequences,candidates)
    evidence=(*existing_evidence(args,candidates,sequences,active,contract),candidates,{})
    raw,evo,domain,verified,pair,_,scaffolds=evidence
    # The family-to-orthogroup mapping is rebuilt separately for each species
    # using actual audited candidate identities, including mixed-family OGs.
    mapped=defaultdict(lambda:defaultdict(set))
    mapped_families=defaultdict(set)
    for og,pids in members.items():
        for pid in pids:
            for family in reference_families:
                if identity(candidates[pid],family)[0] in (C,P):
                    mapped[family_key(family)][og].add(candidates[pid]['Specie'])
                    mapped_families[og].add(family)
    requested=defaultdict(set)
    for template,observations in relationships:
        tid=template['Template ID']
        for _,overrides in branches(tid,template):
            for code,rules in (RULES.get(tid,{})|overrides).items():
                if rules:requested[family_key(template['Role '+code[0]+' family'])].update(rules.split())
    available=defaultdict(set)
    for pid,rule in set(raw)|set(evo)|set(verified):available[pid].add(rule)
    for family,needed in {'ILK':('ILK_ANK','ILK_PSEUDOK'),'paxillin_like':('PAX_LD','PAX_LIM'),
                          'integrin_alpha':('ITGA_FG_GAP','@ALPHA_TAIL')}.items():
        for og in mapped.get(family_key(family),{}):
            for pid in members[og]:
                if identity(candidates[pid],family)[0] in (C,P) and all(rule_state(pid,r,evidence,topo)['state'] in (C,P) for r in needed):
                    scaffolds.setdefault((candidates[pid]['Specie'],family),[]).append(pid)
    contract_hash=hashlib.sha256(j(contract).encode()).hexdigest()
    nodes=[];edges=[];node_symbols=defaultdict(set);pair_count=Counter();default_pairs=0
    for template,observations in relationships:
        tid=template['Template ID'];fa,fb=template['Role A family'],template['Role B family']
        defs=requirements(template,ledger);variants=branches(tid,template)
        for a,sp_a in sorted(mapped.get(family_key(fa),{}).items()):
            for b,sp_b in sorted(mapped.get(family_key(fb),{}).items()):
                if family_key(fa)==family_key(fb) and a>b:continue
                if not sp_a & sp_b:continue
                # Retain only species with members of both current OGs.
                group_a=defaultdict(list);group_b=defaultdict(list)
                for pid in members[a]:group_a[candidates[pid]['Specie']].append(pid)
                for pid in members[b]:group_b[candidates[pid]['Specie']].append(pid)
                shared=sorted(group_a.keys() & group_b.keys())
                assessment={};species_pairs=[];statuses=Counter()
                eligible_a=set();eligible_b=set();eligible_species=set()
                for name,overrides in variants:
                    assessment[name]={side:{pid:endpoint(pid,fam,side,defs,template,(name,overrides),evidence,topo,candidates)
                                        for sp in shared for pid in group[sp]}
                                      for side,fam,group in [('A',fa,group_a),('B',fb,group_b)]}
                for sp in shared:
                    for pa,pb in itertools.product(group_a[sp],group_b[sp]):
                        if pa==pb:continue
                        if args.max_candidate_pairs is not None and sum(pair_count.values())>=args.max_candidate_pairs:
                            raise ValueError('Consensus candidate pair budget exceeded; increase --max-candidate-pairs')
                        alternatives={name:evaluate_pair(tid,name,pa,pb,assessment[name]['A'][pa],assessment[name]['B'][pb],evidence,topo)
                                      for name,_ in variants}
                        state=alternative_state([value['state'] for value in alternatives.values()])
                        eligible=any(v['eligible'] for v in alternatives.values())
                        species_pairs.append(dict(species=sp,candidate_A=pa,candidate_B=pb,status=state,
                                                 default_network_eligible=eligible,mechanisms=alternatives))
                        statuses[state]+=1;pair_count[state]+=1
                        if eligible:eligible_a.add(pa);eligible_b.add(pb);eligible_species.add(sp);default_pairs+=1
                if not species_pairs:continue
                n1,n2=sorted((a,b));forward=(a,b)==(n1,n2)
                ori='A→B' if forward else 'B→A'
                first,second=(fa,fb) if forward else (fb,fa)
                src,dst=(eligible_a,eligible_b) if forward else (eligible_b,eligible_a)
                ref_a={p for p in members[a] if identity(candidates[p],fa)[0] in (C,P)}
                ref_b={p for p in members[b] if identity(candidates[p],fb)[0] in (C,P)}
                ref_src,ref_dst=(ref_a,ref_b) if forward else (ref_b,ref_a)
                node_symbols[a].update(r['reference_A_symbol'] for r in observations)
                node_symbols[b].update(r['reference_B_symbol'] for r in observations)
                status=M if str(template['Curation status']).startswith('Hold') else alternative_state(list(statuses))
                row=dict.fromkeys(EDGE_FIELDS,'')
                row.update(relationship_id=hashlib.sha256(j([tid,a,b]).encode()).hexdigest()[:24],
                    node1_string_id=n1,node2_string_id=n2,source_family=join(candidates[p]['putative_audited_family'] for p in members[n1]),
                    target_family=join(candidates[p]['putative_audited_family'] for p in members[n2]),
                    reference_source_family=first,reference_target_family=second,shared_species=join(eligible_species),
                    shared_species_count=len(eligible_species),evidence='Curated reference-family interaction transferred to current orthogroups',
                    relation=j(dict(Counter(r['Type'] for r in observations))),effects=j(dict(Counter(r['Effect'] for r in observations))),
                    reference_pairs=len({tuple(sorted((r['Source'],r['Target']))) for r in observations}),reference_rows=len(observations),
                    PMIDs=join(m for r in observations for m in re.findall(r'\d+',r['PMID'])),sources=join(r['data_source'] for r in observations),
                    reference_symbols=join(r['Source']+' — '+r['Target'] for r in observations),
                    source_candidates=join(src),target_candidates=join(dst),
                    source_protein_names=join(candidates[p].get('protein_name','') for p in ref_src),
                    target_protein_names=join(candidates[p].get('protein_name','') for p in ref_dst),
                    template_id=tid,template_orientation=ori,endpoint_A_orthogroup=a,endpoint_B_orthogroup=b,
                    curation_status=template['Curation status'],mechanism=template['Mechanism branch (proposed)'],
                    mechanism_type=join(mechanism_type(template,name) for name,_ in variants),
                    direction_caution='Reference direction is preserved in source rows; functional transfer is a hypothesis',
                    reference_relationships_json=j(observations),reference_source_candidates=join(ref_src),
                    reference_target_candidates=join(ref_dst),reference_shared_species=join(sp_a & sp_b),
                    orthogroup_shared_species=join(shared),orthogroup_shared_species_count=len(shared),
                    compatibility_status=status,default_network_eligible=str(bool(eligible_species)).lower(),
                    compatible_species=join(eligible_species),compatibility_counts_json=j(dict(statuses)),
                    mechanistic_alternatives_json=j([{'branch':name,'mechanism':template['Mechanism branch (proposed)'],
                       'mechanism_type':mechanism_type(template,name),'context_gate':template['Pair-specific compatibility gate'],
                       'curation_note':template['Curation note'],'requirement_rule_overrides':overrides,
                       'reference_urls':template.get('Additional mechanistic source')} for name,overrides in variants]),
                    requirement_definitions_json=j(defs),candidate_requirement_observations_json=j(assessment),
                    species_pair_compatibility_json=j(species_pairs),source_contract_sha256=contract_hash,
                    source_contract_json=j(contract) if not edges else '',schema_version=SCHEMA)
                edges.append(row)
    for og,pids in sorted(members.items()):
        families=sorted(mapped_families[og]);details=[];states=[]
        specs={family:node_req.get(family,{}) for family in families}
        for pid in pids:
            row=candidates[pid]
            identities={family:dict(zip(('state','reason'),identity(row,family))) for family in families}
            rules=set(available[pid])
            for family in families:
                rules.update(str(specs[family].get('Existing rule IDs (reuse where applicable)') or '').replace(';',' ').split())
                rules.update(requested[family_key(family)])
                rules.update({'integrin_alpha':('@ALPHA_TAIL',),'integrin_beta':('@BETA_TAIL',),
                              'tetraspanin_like':('@TETRASPANIN_TOPOLOGY',)}.get(family,()))
            assessed={rule:rule_state(pid,rule,evidence,topo) for rule in sorted(rules)}
            status=P if any(v['state'] in (C,P) for v in identities.values()) and (row.get('Consolidated_architecture') or any(v['state'] in (C,P) for v in assessed.values())) else U
            if identities and all(v['state']==I for v in identities.values()):status=I
            states.append(status)
            record={k:row.get(k,'') for k in ('protein_id','Specie','putative_audited_family','protein_name','length',
                     'Pfam_architecture','NCBI_CDD_architecture','Consolidated_architecture','grade','Adhesome_tier',
                     'Primary_functional_branch','Specific_module_or_role','Current_workflow_module','Classification_confidence','Review_status',
                     'orthogroup_reconciliation_status','current_species_orthogroup_family_status')}
            record.update(projected_reference_families=identities,compatibility_status=status,
                          topology=public_topology(topo.get(pid)),functional_domain_observations=list(domain[pid].values()),
                          rule_observations=assessed,sequence_sha256=hashlib.sha256(sequences[pid].encode()).hexdigest())
            details.append(record)
        species={d['Specie'] for d in details};counts=defaultdict(Counter)
        for d in details:counts[d['Specie']][d['putative_audited_family']]+=1
        node=dict.fromkeys(NODE_FIELDS,'')
        node.update(identifier=og,Family=join(d['putative_audited_family'] for d in details),species=join(species),
                    member_count=len(pids),species_count=len(species),member_ids=join(pids),annotation=join(d['protein_name'] for d in details),
                    layer=join(d['Primary_functional_branch'] for d in details),grades=join(d['grade'] for d in details),node=og,
                    projected_reference_families=join(families),reference_transfer_status='Transferred endpoint' if node_symbols[og] else 'No mapped reference relationship',
                    orthogroup_compatibility_status=alternative_state(states),candidate_compatibility_counts=j(dict(Counter(states))),
                    node_requirements_json=j(specs),membership_audit_json=j({'current_member_count':len(pids),
                    'family_counts_by_species':{sp:dict(c) for sp,c in counts.items()}}),candidate_evidence_json=j(details),
                    reference_symbols=join(node_symbols[og]),source_contract_sha256=contract_hash,
                    source_contract_json=j(contract) if not nodes else '',schema_version=SCHEMA)
        node.update({'Supported protein names':join(d['protein_name'] for d in details if d['compatibility_status'] in (C,P)),
                     'Adhesome tier':join(d['Adhesome_tier'] for d in details),'Functional branch':node['layer'],
                     'Functional module or role':join(d['Specific_module_or_role'] for d in details),
                     'Classification confidence':join(d['Classification_confidence'] for d in details),
                     'Supported members':join(d['protein_id'] for d in details if d['compatibility_status'] in (C,P))})
        nodes.append(node)
    validate(nodes,edges,candidates,members)
    summary={'schema':SCHEMA,'inputs_sha256':contract,'source_contract_sha256':contract_hash,'orthogroup_nodes':len(nodes),
             'candidate_records':len(candidates),'unassigned_orthogroup_candidates':len(candidates)-len(active),
             'species':sorted({r['Specie'] for r in candidates.values()}),'transfer_relationships':len(edges),
             'relationship_statuses':dict(Counter(r['compatibility_status'] for r in edges)),
             'default_network_edges':sum(r['default_network_eligible']=='true' for r in edges),
             'candidate_pair_statuses':dict(pair_count),'default_network_candidate_pairs':default_pairs,
             'unmapped_reference_rows':unmapped_reference_rows,'topology_verified':len(topo),
             'categorical_assessment_ledger_used':bool(args.ledger)}
    out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory(prefix='.consensus-',dir=out) as tmp:
        tmp=Path(tmp);write_tsv(tmp/NODE_FILE,nodes,NODE_FIELDS);write_tsv(tmp/EDGE_FILE,edges,EDGE_FIELDS)
        (tmp/'consensus_report.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        for name in (NODE_FILE,EDGE_FILE,'consensus_report.json'):(tmp/name).replace(out/name)
    print(json.dumps(summary,ensure_ascii=False,indent=2))


def validate(nodes,edges,candidates,members):
    if set(unique(nodes,'identifier'))!=set(members):
        raise ValueError('Consensus node membership differs from current orthogroups')
    unique(edges,'relationship_id')
    for row in edges:
        a,b=row['endpoint_A_orthogroup'],row['endpoint_B_orthogroup']
        pairs=json.loads(row['species_pair_compatibility_json'])
        seen={(p['candidate_A'],p['candidate_B']) for p in pairs}
        expected={(pa,pb) for pa in members[a] for pb in members[b] if pa!=pb and candidates[pa]['Specie']==candidates[pb]['Specie']}
        if seen!=expected or len(seen)!=len(pairs):
            raise ValueError('Incomplete or duplicated current same-species pairs: '+row['relationship_id'])
        for p in pairs:
            if p['species']!=candidates[p['candidate_A']]['Specie'] or p['status'] not in STATES:
                raise ValueError('Invalid candidate pair evidence')
            if p['default_network_eligible']!=any(v['eligible'] for v in p['mechanisms'].values()):
                raise ValueError('Inconsistent eligibility')


def configure(parser):
    parser.add_argument('--post-analysis',type=Path,required=True,help='Completed current post-analysis network directory')
    parser.add_argument('--fasta',type=Path,required=True,help='Current audited candidate FASTA')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--reference-dir',type=Path,default=ROOT/'config/post_analysis/consensus')
    parser.add_argument('--orthology',type=Path,help='Current candidate_report.tsv or orthology directory')
    parser.add_argument('--species',action='append',help='Include this species; repeat for multiple species (default: all)')
    for name in ('evidence-dir','evidence-fasta','cdd','catalytic','evolutionary','topology'):
        parser.add_argument('--'+name,type=Path)
    parser.add_argument('--max-candidate-pairs',type=int,help='Optional maximum number of assessed same-species candidate pairs')
    parser.set_defaults(func=main)


def add_command(subparsers):
    configure(subparsers.add_parser('consensus-network',help='Reconcile current candidate orthogroups and transfer reviewed reference mechanisms'))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    configure(cli)
    main(cli.parse_args())
