"""Frozen calibration feature resources and ungated raw-FASTA feature extraction.

This module never runs recruitment, uses Stage 1 decisions, transfers annotations
by exact sequence identity, or fits against validation labels.
"""
import csv
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

_SCRIPTS=Path(__file__).resolve().parents[1]/'scripts'
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0,str(_SCRIPTS))

SCHEMA='calibration_context_raw_sequence_features_v1'
BLAST_FIELDS='qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'
BUILDERS=('classifier.py','family_gate.py','raw_sequence_features.py','cdd_features.py',
          'identity_rule_features.py','posthoc_rule_features.py','family_signature_features.py')


def model_file(path):
    return path/'adhesome_ml.joblib' if path.is_dir() else path


def model_compatible_resources(saved,c):
    _,current=c.configured_vocab(c._BUNDLE)
    for key in ('family_architecture','family_identity','stage2_evidence','detection','motif_master',
                'motif_context','adhesion_core_motifs'):
        if key in saved['provenance'] and current.get(key)!=saved['provenance'][key]:
            raise ValueError(f'Model feature resource changed: {key}; use matching resources or retrain')


def prepare(args,c):
    """Package existing calibration evidence; performs no searches or model fitting."""
    from family_gate import read_cohort, _require_calibrated_model
    out=args.out
    if out.exists():raise ValueError('Contextual evidence output already exists; choose a new directory')
    saved=c.joblib.load(model_file(args.model));_require_calibrated_model(saved,'Raw FASTA preparation')
    model_compatible_resources(saved,c)
    branch=args.calibration
    rows,sequences,_=read_cohort(branch,c)
    if c.sha(branch/'reports/predictions.tsv')!=saved['provenance'].get('labels'):
        raise ValueError('Calibration labels differ from the model training provenance; do not use validation here')
    raw,hashes,status=c.read_stage1_evidence(branch/'handoff/detection')
    for name,digest in hashes.items():
        if saved['provenance'].get(name)!=digest:
            raise ValueError('Calibration raw evidence differs from model training: '+name)
    controls={c.row_id(r) for r in rows}
    if {__import__('hashlib').sha256(sequences[i].encode()).hexdigest() for i in controls}!=set(saved['calibration_sequence_hashes']):
        raise ValueError('Calibration sequence cohort differs from model fitting cohort')
    library=args.pfam_library or c._BUNDLE/'resource_library/detection/databases/pfam/adhesome_v1.0.hmm'
    metadata_path=Path(str(library)+'.metadata.json')
    metadata=json.loads(metadata_path.read_text(encoding='utf-8'))
    if c.sha(library)!=metadata['library_sha256']:raise ValueError('Pfam library checksum mismatch')
    sources={'pfam_metadata.json':metadata_path}
    for kind in ('ga','fallback'):
        source=Path(str(library)+'.'+kind+'.hmm')
        if c.sha(source)!=metadata['split_sha256'][kind]:raise ValueError('Pfam split checksum mismatch: '+kind)
        sources[kind+'.hmm']=source
    configurations=[]; origins=[]
    for scan_path in sorted((branch/'handoff/detection').glob('*/domains/scan.json')):
        scan=json.loads(scan_path.read_text(encoding='utf-8'))
        species=scan_path.parent.parent
        if scan['metadata_sha256']!=c.sha(metadata_path):raise ValueError('Pfam metadata does not match calibration scan')
        if c.sha(scan_path) not in saved['provenance'].values():raise ValueError('Calibration scan receipt is not in model provenance')
        hom=json.loads((species/'homology/homology.json').read_text(encoding='utf-8'))
        config={'thresholds':scan['thresholds'],'search_space':scan['search_space'],'homology_evalue':hom['evalue']}
        from evidence_coverage import reference_input
        for name in ('search_references.faa','metazoan_references.faa'):
            ref=reference_input(species/'homology',hom,name)
            config[name]=c.sha(ref);sources.setdefault(name,ref)
        configurations.append(config);origins.append(str(species.resolve()))
    if not configurations or any(x!=configurations[0] for x in configurations):
        raise ValueError('Raw prediction requires one consistent calibration search configuration')
    if configurations[0]['search_space']!=len(metadata['models']):raise ValueError('Calibration Pfam search-space mismatch')
    bank=args.model if args.model.is_dir() else args.model.parent
    for name,key in [('cdd_calibration_references.faa','frozen_cdd_reference_fasta'),
                     ('cdd_calibration_references.json','frozen_cdd_reference_metadata'),
                     ('cdd_calibration_references.manifest.json','frozen_cdd_reference_manifest')]:
        if c.sha(bank/name)!=saved['provenance'].get(key):raise ValueError('Model CDD bank checksum mismatch: '+name)
        sources[name]=bank/name
    manifest=json.loads((bank/'cdd_calibration_references.manifest.json').read_text(encoding='utf-8'))
    if manifest.get('validation_reference_records_included') is not False:
        raise ValueError('Context bank must exclude validation-derived references')
    # All validation precedes any writes. Temporary staging avoids publishing a partial library.
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='raw_context_prepare_',dir=str(out.parent)) as temp:
        stage=Path(temp)/'library';stage.mkdir()
        for name,source in sources.items():shutil.copyfile(source,stage/name)
        raw_by_id={r['protein_id']:r for r in raw}
        evidence=[{k:v for k,v in raw_by_id.get(ident,{'protein_id':ident}).items()
                  if k in ('protein_id','ml_domain_hits_json','ml_homology_hits_json','ml_reciprocal_pair_count','ml_seq_len_aa')}
                  for ident in sorted(controls)]
        evidence=c.apply_scan_status(evidence,status)
        (stage/'calibration_raw_features.json').write_text(json.dumps(evidence,sort_keys=True),encoding='utf-8')
        (stage/'motifs.json').write_text(json.dumps(saved['motifs']),encoding='utf-8')
        (stage/'model_feature_names.json').write_text(json.dumps({name:list(saved[name].named_steps['vectorizer'].get_feature_names_out()) for name in ('binary','family')}),encoding='utf-8')
        receipt={'schema':SCHEMA,'model_sha256':c.sha(model_file(args.model)),
            'calibration_records':len(rows),'calibration_evidence_records':len(evidence),
            'calibration_labels_sha256':saved['provenance']['labels'],'calibration_sources':origins,
            'validation_used':False,'stage1_decisions_used_as_features':False,
            'configuration':configurations[0],
            'builders':{name:c.sha(Path(__file__).parent/name) for name in BUILDERS},
            'domain_parser_sha256':c.sha(c._BUNDLE/'resource_library/detection/parse_adhesome_domtblout.py'),
            'artifacts':{p.name:c.sha(p) for p in sorted(stage.iterdir())}}
        (stage/'manifest.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
        stage.rename(out)
    print(json.dumps({'contextual_evidence':str(out),'calibration_records':len(rows),
        'searches_launched':False,'model_retrained':False,'raw_fasta_ready':True},indent=2))
    return 0


def load(path,model,saved,c):
    receipt=json.loads((path/'manifest.json').read_text(encoding='utf-8'))
    if receipt.get('schema')!=SCHEMA or receipt.get('validation_used') is not False:
        raise ValueError('Unsupported or non-calibration raw feature library')
    if receipt['model_sha256']!=c.sha(model_file(model)):raise ValueError('Raw feature library belongs to a different model; prepare it again')
    for name,digest in receipt['artifacts'].items():
        if Path(name).name!=name or c.sha(path/name)!=digest:raise ValueError('Raw feature artifact changed: '+name)
    for name,digest in receipt['builders'].items():
        if c.sha(Path(__file__).parent/name)!=digest:raise ValueError('Feature builder changed; prepare contextual evidence again: '+name)
    if c.sha(c._BUNDLE/'resource_library/detection/parse_adhesome_domtblout.py')!=receipt['domain_parser_sha256']:
        raise ValueError('Pfam parser changed; prepare contextual evidence again')
    model_compatible_resources(saved,c)
    return receipt


def run(command,log):
    """Stream tool output to disk, with bounded terminal heartbeat and exit checking."""
    with log.open('w',encoding='utf-8') as stream:
        process=subprocess.Popen([str(x) for x in command],stdout=stream,stderr=subprocess.STDOUT)
        try:
            started=time.monotonic()
            while True:
                try:code=process.wait(timeout=30);break
                except subprocess.TimeoutExpired:print(f'[raw features] {Path(command[0]).name}: {int(time.monotonic()-started)}s elapsed',flush=True)
        except BaseException:
            process.terminate();process.wait();raise
    if code:raise ValueError(f'Raw feature command failed ({code}): {log.read_text(encoding="utf-8")[-2000:]}')


def scan(records,path,receipt,c,threads=1):
    """Scan every query; return raw evidence only, never candidate/recruitment calls."""
    if not 1<=len(records)<=250:raise ValueError('Raw feature batches must contain 1-250 sequences')
    if threads<1:raise ValueError('--threads must be positive')
    for tool in ('hmmpress','hmmscan','blastp'):
        if not shutil.which(tool):raise ValueError('Raw FASTA prediction requires '+tool+' in PATH')
    metadata=json.loads((path/'pfam_metadata.json').read_text(encoding='utf-8'))
    config=receipt['configuration']
    detection=c._BUNDLE/'resource_library/detection'
    if str(detection) not in sys.path:sys.path.insert(0,str(detection))
    import parse_adhesome_domtblout as parser
    from shared_inputs import pressed_hmm
    with tempfile.TemporaryDirectory(prefix='adhesome_raw_features_') as temp:
        root=Path(temp);species=root/'raw_input';(species/'domains').mkdir(parents=True);(species/'homology').mkdir()
        query=root/'queries.faa'
        ids={f'raw_input__q{i:06d}':r['protein_id'] for i,r in enumerate(records,1)}
        query.write_text(''.join(f'>{internal}\n{r["sequence"]}\n' for internal,r in zip(ids,records)),encoding='utf-8')
        parts=[]
        for kind in ('ga','fallback'):
            if not (path/(kind+'.hmm')).stat().st_size:continue
            print('[raw features] Pfam '+kind+' scan',flush=True)
            local=pressed_hmm(path/(kind+'.hmm'),metadata['split_sha256'][kind],
                              lambda command:run(command,root/(kind+'.press.log')))
            part=root/(kind+'.domtblout')
            cmd=['hmmscan','--cpu',str(threads),'--noali','-Z',str(config['search_space']),
                 '--domZ',str(config['search_space']),'--domtblout',part]
            cmd+=['--cut_ga'] if kind=='ga' else ['-E','100','--domE','100']
            run(cmd+[local,query],root/(kind+'.scan.log'));parts.append(part)
        combined=root/'combined.domtblout';combined.write_text(''.join(p.read_text() for p in parts),encoding='utf-8')
        mapping={k:v['name'] for k,v in metadata['models'].items()}
        thresholds=config['thresholds']
        hits=parser.parse(combined,mapping,metadata['models'],thresholds['i'],thresholds['c'],thresholds['profile_coverage'])
        with (species/'domains/domains.csv').open('w',newline='',encoding='utf-8') as handle:
            writer=csv.DictWriter(handle,fieldnames=parser.FIELDS);writer.writeheader()
            writer.writerows(r for r in hits if r['decision']=='retained')
        for direction,source,target in [('forward',path/'search_references.faa',query),('reverse',query,path/'metazoan_references.faa')]:
            print('[raw features] '+direction+' homology',flush=True)
            run(['blastp','-query',source,'-subject',target,'-evalue',str(config['homology_evalue']),
                 '-num_threads',str(threads),'-max_target_seqs','1000000','-max_hsps','1',
                 '-outfmt','6 '+BLAST_FIELDS,'-out',species/'homology'/(direction+'.tsv')],root/(direction+'.log'))
        raw,_,_=c.read_stage1_evidence(root)
        for row in raw:
            if row['protein_id'] not in ids:raise ValueError('Unexpected raw feature query ID')
            row['protein_id']=ids[row['protein_id']]
        # Explicit IDs support arbitrary FASTA headers; no species prefix is required.
        status=[{'protein_ids':[r['protein_id'] for r in records],
                 'domain_tested':True,'motif_tested':True,'forward_tested':True,'reverse_tested':True}]
        return raw,{},status
