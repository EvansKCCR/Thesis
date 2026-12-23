"""Project reviewed molecular mechanisms onto the current candidate cohort."""
from collections import Counter, defaultdict
import hashlib
import json

from build_adhesome_reference import UNASSIGNED, fingerprint
from build_family_requirement_assessment import compile_library, content, csv_out
from family_requirement_final_tables import NODE_FIELDS, NODE_ALIASES, POINT_FIELDS
from family_requirement_release import FEATURE_KEY, load_network
from family_requirement_sources import digest, keyed, read_rows, sequence_digest


def write_rows(path, rows):
    rows = list(rows)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    csv_out(path, rows, fields)


def same_identity(row, known):
    return bool(known and (row['Specie'], row['putative_audited_family'], row['Orthology_Orthogroup']) ==
                (known['species'], known['family'], known['orthogroup']))


def exact_prior(row, known, sequences):
    return (same_identity(row, known) and fingerprint(row) == known['fingerprint'] and
            row['protein_id'] in sequences and sequence_digest(sequences[row['protein_id']]) == known['sequence_sha256'])


def protein_node(row, role, cfg, known, prior):
    """Use current identity fields; retain evidence only from an exact prior record."""
    historic = set(NODE_FIELDS) | set(NODE_ALIASES.values()) | {
        'Observed_motif_loci', 'Detected_motif_rule_ids', 'Atlas_node_observed_support_0_100',
        'Atlas_node_score_0_100', 'Completion_normalized_support_0_100'}
    historic |= {name for _, _, names in POINT_FIELDS.values() for name in names}
    node = {key:prior[key] for key in sorted(historic) if key in prior}
    if 'Reviewed_node_evidence_json' in prior:
        node['Reviewed_node_evidence_json']=prior['Reviewed_node_evidence_json']
    node.update(protein_id=row['protein_id'], Species=row['Specie'], Orthogroup=row['Orthology_Orthogroup'],
        Node_type='protein', Network_role=role, putative_audited_family=row['putative_audited_family'],
        protein_name=row.get('protein_name',''), Length_aa=row.get('length',''), Review_status=row.get('Review_status',''),
        Current_adhesome_tier=row['Adhesome_tier'], Current_final_selection=row.get('Selection_priority',''),
        Library_grade=row.get('grade',''), Library_assignment_confidence=row.get('assignment_confidence',''),
        Primary_functional_branch=row.get('Primary_functional_branch',''),
        Secondary_functional_branches=row.get('Secondary_functional_branches',''),
        Specific_module_or_role=row.get('Specific_module_or_role',''), Classification_confidence=row.get('Classification_confidence',''),
        Classification_basis=row.get('Classification_basis',''), Literature_source_URLs=row.get('Literature_source_URLs',''),
        Classification_replay_status=row.get('Classification_replay_status',''),
        Reference_family_for_tier=row.get('Reference_family_for_tier',''),
        Current_workflow_module=row.get('Current_workflow_module',''),
        Current_workflow_module_basis=row.get('Current_workflow_module_basis',''),
        Pfam_architecture=row.get('Pfam_architecture',''), CDD_architecture=row.get('NCBI_CDD_architecture',''),
        Architecture_status=row.get('architecture_match') or node.get('Architecture_status',''),
        Missing_domain_review=row.get('missing_domain') or node.get('Missing_domain_review',''),
        Taxonomic_class=row.get('Taxonomic_class',''), Reference_support=row.get('Orthology_reference_support',''),
        Node_membership=known.get('membership','Tier-assigned'), Node_claim_status='Computational blueprint hypothesis',
        Family_config_id=cfg.get('family_id',''), Configured_requirements='', Existing_candidate_rule_ids=known.get('existing_candidate_rule_ids','') or ';'.join(json.loads(cfg.get('existing_rule_ids_family_union') or '[]')))
    for key in ('DeepLoc','DeepTMHMM','SignalP'):
        node[key] = row.get(key) or node.get(key,'')
    for key,value in row.items():
        if key.casefold().startswith(('orthology_hog','phylogeny','phylogenetic','final_annotation','architecture_','posthoc_')):
            node[key] = value
    if cfg:
        expected = cfg.get('expected_modules','')
        node['Expected_modules'] = node.get('Expected_modules') or expected
    return node


def reviewed_prior(root):
    """Prefer the reconciled release when supplied; verify its recorded table checksums."""
    if not root:
        return None,{},[]
    if (root/'final evidence'/'audit_summary.json').is_file():
        root=root/'final evidence'
    files=[root/name for name in ('schistosoma_adhesome_node_evidence.csv','schistosoma_adhesome_proposed_edges.csv','edge_feature_evidence.csv')]
    summary=root/'audit_summary.json'; provenance=root/'audit_provenance.json'
    if not summary.is_file() or not provenance.is_file():
        return root,{},files
    metadata=json.loads(summary.read_text(encoding='utf-8-sig'))
    if 'outputs_sha256' not in metadata:
        return root,{},files
    for path in files:
        if digest(path)!=metadata['outputs_sha256'].get(path.name):
            raise ValueError('Reviewed network checksum mismatch: '+str(path))
    review=json.loads(provenance.read_text(encoding='utf-8-sig'))
    return root,review.get('node_evidence',{}),files+[summary,provenance]


def reconstruct(classified, registry, sequences, prior_dir=None, max_edges=None):
    rows = keyed(classified, 'protein_id')
    known_nodes = registry['known_nodes']
    family_configs = keyed(registry['family_requirements']['families'], 'family')
    prior_dir,reviewed_evidence,_=reviewed_prior(prior_dir)
    previous_nodes, previous_edges, previous_features = load_network(prior_dir) if prior_dir else ({},{},{})
    exact = {pid for pid,row in rows.items() if exact_prior(row, known_nodes.get(pid), sequences)}
    nodes, retained = {}, set()
    for pid,row in sorted(rows.items()):
        known = known_nodes.get(pid,{})
        if row.get('Classification_replay_status')=='SOURCE_NEGATIVE_EXCLUDED':
            continue
        same = pid in exact
        if row['Adhesome_tier'] == UNASSIGNED and not same:
            continue
        reference=row.get('Reference_family_for_tier') or row['putative_audited_family']
        role = known['role'] if same else registry['family_roles'].get(reference,'UNMAPPED_ROLE')
        if not same and row.get('final_annotation_scope') in ('fragment_candidate','architecture_family_candidate','unresolved','domain_only'):
            role='UNMAPPED_ROLE'
        prior = previous_nodes.get(pid,{}) if pid in exact else {}
        if prior and any(prior.get(a,'') != row.get(b,'') for a,b in (
                ('Species','Specie'),('Orthogroup','Orthology_Orthogroup'),('putative_audited_family','putative_audited_family'),
                ('Pfam_architecture','Pfam_architecture'),('CDD_architecture','NCBI_CDD_architecture'))):
            raise ValueError('Prior node evidence disagrees with the reviewed identity: '+pid)
        if prior and pid in reviewed_evidence:
            prior=dict(prior,Reviewed_node_evidence_json=content(reviewed_evidence[pid]))
        nodes[pid] = protein_node(row, role, family_configs.get(reference,{}), known if same else {}, prior)
        if same:
            retained.add(pid)

    species = sorted({n['Species'] for n in nodes.values()})
    for pid,node in registry['nonprotein_nodes'].items():
        if node['Species'] in species:
            nodes[pid] = dict(node, putative_audited_family='', Orthogroup='', Pfam_architecture='', CDD_architecture='')
    by_role = defaultdict(list)
    for pid,node in nodes.items():
        by_role[node['Species'],node['Network_role'],node['Node_type']].append(pid)

    template_ids = {t['template_id'] for t in registry['templates']}
    atlas_rules = {r['rule_id'] for r in registry['motif_rules']}
    edges, signatures = {}, set()

    def add_edge(seed, pair_features, historical=False):
        eid = seed['Edge_ID']; a,b = seed['Source_protein_id'],seed['Target_protein_id']
        if a not in nodes or b not in nodes or a == b:
            return
        if not (nodes[a]['Species'] == nodes[b]['Species'] == seed['Species']):
            raise ValueError('Cross-species edge: '+eid)
        if seed['Template_ID'] not in template_ids:
            raise ValueError('Unknown template on '+eid)
        if any(nodes[p]['Network_role'] != seed[f'{side}_role'] or nodes[p]['Node_type'] != seed[f'{side}_node_type']
               for p,side in ((a,'Source'),(b,'Target'))):
            return
        signature = (seed['Template_ID'],a,b,seed['Mechanism'],seed.get('Interaction_type',''))
        if signature in signatures:
            if historical:
                raise ValueError('Duplicate historical edge mechanism: '+eid)
            return
        if eid in edges:
            raise ValueError('Duplicate edge identifier: '+eid)
        if max_edges is not None and len(edges)>=max_edges:
            raise ValueError(f'Network exceeds the requested --max-proposed-edges {max_edges}; select a smaller cohort or raise the explicit limit')
        signatures.add(signature)
        edge = {key:value for key,value in seed.items() if key!='requirements'}
        for pid,side in ((a,'Source'),(b,'Target')):
            n = nodes[pid]
            edge.update({side+'_protein_name':n.get('protein_name',''),side+'_orthogroup':n.get('Orthogroup',''),
                         side+'_family':n.get('putative_audited_family','')})
        # Preserve exact pairs, with source observations only when both sequence contracts hold.
        prior = previous_edges.get(eid,{})
        prior_allowed = historical and all(nodes[p]['Node_type']!='protein' or p in exact for p in (a,b))
        if prior_allowed and prior:
            if (prior['Source_protein_id'],prior['Target_protein_id'],prior['Template_ID']) != (a,b,edge['Template_ID']):
                raise ValueError('Prior edge identity differs for '+eid)
            for key in ('Atlas_edge_score_0_100','Atlas_edge_observed_support_0_100'):
                if key in prior: edge[key]=prior[key]
        features = []
        for item in pair_features:
            side,protein,req = item['Endpoint'],item['protein_id'],item['Requirement']
            if side in ('A','B'):
                expected = a if side=='A' else b
                if protein!=expected or nodes[protein]['Node_type']!='protein':
                    raise ValueError('Invalid endpoint requirement on '+eid)
                if req not in atlas_rules and not req.startswith('DOMAIN_PRESCREEN:'):
                    raise ValueError('Unknown mechanistic rule '+req+' on '+eid)
            elif side!='PAIR' or protein:
                raise ValueError('Invalid pair requirement on '+eid)
            feature = dict(Edge_ID=eid, Template_ID=edge['Template_ID'], **item)
            timing = tuple(feature[k] for k in FEATURE_KEY)
            if prior_allowed and timing in previous_features:
                feature.update(previous_features[timing])
                feature['evidence_reuse']='exact reviewed endpoints and sequence hashes'
            else:
                feature['feature_state']='assessment_pending'
                feature['evidence_reuse']='current assessment required'
            features.append(feature)
        keyed(features,*FEATURE_KEY,allow_empty=('protein_id',))
        edge['requirements_json'] = content(features)
        edges[eid] = edge

    for seed in registry['curated_edges']:
        if all(p in retained or (p in nodes and nodes[p]['Node_type']!='protein')
               for p in (seed['Source_protein_id'],seed['Target_protein_id'])):
            add_edge(seed,seed['requirements'],historical=True)

    # Project newly classified exact-family roles, retaining curated subtype, mechanism and context alternatives.
    historical_species = {n['species'] for n in known_nodes.values()}
    for template in registry['templates']:
        for pattern in template['projection_patterns']:
            for specie in species:
                def eligible(side):
                    prefix=side.lower(); role=pattern[side+'_role']; kind=pattern[side+'_node_type']
                    candidates=by_role[specie,role,kind]
                    if kind=='protein':
                        return [pid for pid in candidates if (nodes[pid].get('Reference_family_for_tier') or nodes[pid]['putative_audited_family']) in pattern[prefix+'_families']]
                    if not candidates:
                        pid=specie.replace(' ','_')+'::'+role
                        nodes[pid]=dict(protein_id=pid,Species=specie,Node_type=kind,Network_role=role,protein_name=role,
                            putative_audited_family='',Orthogroup='',Pfam_architecture='',CDD_architecture='',
                            Node_membership='Mechanistic template entity',Node_claim_status='Computational blueprint hypothesis')
                        candidates.append(pid)
                    return candidates
                a_set,b_set=eligible('Source'),eligible('Target')
                # Build alternative annotations once per endpoint rather than once for every Cartesian pair.
                alternatives_a,alternatives_b={},{}
                for a in a_set:
                    for b in b_set:
                        if specie in historical_species and all(p in retained or nodes[p]['Node_type']!='protein' for p in (a,b)):
                            continue
                        if a==b:
                            continue
                        if a not in alternatives_a: alternatives_a[a]='; '.join(p for p in a_set if p!=a)
                        if b not in alternatives_b: alternatives_b[b]='; '.join(p for p in b_set if p!=b)
                        edge_id='EDGE_'+hashlib.sha256(content([template['template_id'],pattern['pattern_id'],specie,a,b]).encode()).hexdigest()[:24]
                        new = {k:v for k,v in pattern.items() if k not in ('endpoint_a_requirements','endpoint_b_requirements','pair_requirements','source_families','target_families')}
                        new.update(Edge_ID=edge_id,Species=specie,Source_protein_id=a,Target_protein_id=b,
                            Edge_confidence='Proposed mechanism-specific computational hypothesis',Interface_resolution='Exact interface unresolved',
                            Alternative_A_count=len(a_set)-1,Alternative_B_count=len(b_set)-1,
                            Alternative_A_IDs=alternatives_a[a],Alternative_B_IDs=alternatives_b[b])
                        reqs=[dict(Endpoint=side,protein_id=protein,Requirement=rid) for side,protein,field in (
                              ('A',a,'endpoint_a_requirements'),('B',b,'endpoint_b_requirements'),('PAIR','','pair_requirements'))
                              for rid in pattern[field] if side=='PAIR' or nodes[protein]['Node_type']=='protein']
                        add_edge(new,reqs)

    # Non-protein entities are retained only if curated or used by a projected relationship.
    connected={edge[field] for edge in edges.values() for field in ('Source_protein_id','Target_protein_id')}
    nodes={pid:node for pid,node in nodes.items() if node['Node_type']=='protein' or pid in connected or pid in registry['nonprotein_nodes']}
    requirements=defaultdict(set)
    for req in registry['family_requirements']['requirements']:
        requirements[req['family_id']].add(req['requirement_id'])
    endpoint_rules=defaultdict(set)
    for edge in edges.values():
        for item in json.loads(edge['requirements_json']):
            if item['Endpoint'] in ('A','B'):
                endpoint_rules[item['protein_id']].add(item['Requirement'])
    degree=Counter(pid for edge in edges.values() for pid in (edge['Source_protein_id'],edge['Target_protein_id']))
    for pid,node in nodes.items():
        node['Degree']=degree[pid]
        node['Configured_requirements']=';'.join(sorted(requirements[node.get('Family_config_id','')]))
        scoped=set(filter(None,node.get('Existing_candidate_rule_ids','').split(';')))
        node['Existing_candidate_rule_ids']=';'.join(sorted(scoped | endpoint_rules[pid]))
    return nodes,edges,dict(protein_nodes=sum(n['Node_type']=='protein' for n in nodes.values()),
        nonprotein_nodes=sum(n['Node_type']!='protein' for n in nodes.values()),proposed_edges=len(edges),
        retained_prior_sequence_contracts=len(exact),unconfigured_protein_nodes=sum(n['Node_type']=='protein' and not n['Configured_requirements'] for n in nodes.values()))


def evaluation_inputs(node_file, edge_file, registry, overrides):
    nodes=keyed(read_rows(node_file),'protein_id')
    edges=keyed(read_rows(edge_file),'Edge_ID')
    data={k:list(v) for k,v in registry['family_requirements'].items()}
    definitions=keyed(data['requirements'],'requirement_id')
    families=keyed(data['families'],'family_id')
    candidates, targets, features = [], [], []
    for pid,node in nodes.items():
        if node['Node_type']!='protein': continue
        fid=node['Family_config_id']; family=families.get(fid,{})
        candidate=dict(protein_id=pid,family_id=fid,family=node['putative_audited_family'],orthogroup=node['Orthogroup'],species=node['Species'],
            existing_candidate_rule_ids=node['Existing_candidate_rule_ids'],new_reference_expected_modules=family.get('expected_modules',''))
        candidates.append(candidate)
        for rid in filter(None,node['Configured_requirements'].split(';')):
            definition=definitions[rid]
            targets.append(dict(protein_id=pid,family_id=fid,orthogroup=node['Orthogroup'],requirement_id=rid,
                requirement_type=definition['requirement_type'],expected_feature=definition['expected_feature'],
                applicability='REVIEW_REQUIRED',assessment_state='NOT_EVALUATED',existing_candidate_rule_ids=candidate['existing_candidate_rule_ids'],scoring_eligible='false'))
    for eid,edge in edges.items():
        a,b=edge['Source_protein_id'],edge['Target_protein_id']
        if a not in nodes or b not in nodes or not nodes[a]['Species']==nodes[b]['Species']==edge['Species']:
            raise ValueError('Invalid graph endpoints: '+eid)
        for f in json.loads(edge.pop('requirements_json')):
            if f['Edge_ID']!=eid or f['Template_ID']!=edge['Template_ID'] or (f['Endpoint'] in ('A','B') and f['protein_id']!=(a if f['Endpoint']=='A' else b)):
                raise ValueError('Corrupt edge requirement: '+eid)
            features.append(f)
    data.update(candidates=candidates,targets=targets,old_library={'reference_groups':{},'policy':{}})
    return compile_library(data,overrides),(nodes,edges,keyed(features,*FEATURE_KEY,allow_empty=('protein_id',)))
