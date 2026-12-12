"""Build consensus single-copy gene trees and species trees from saved inference.

This is separate from the optional adhesome-family tree workflow. It uses the
benchmark-core occupancy table, MAFFT L-INS-i, trimAl gappyout, IQ-TREE ML gene
trees, a concatenated IQ-TREE analysis, and either ASTRAL-IV or ASTRAL-III.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

_LAYOUT_BUNDLE_ROOT=next(p for p in Path(__file__).resolve().parents
                         if (p/'config/layout_paths.json').is_file() and (p/'pipeline_paths.py').is_file())
if str(_LAYOUT_BUNDLE_ROOT) not in sys.path:
    sys.path.insert(0,str(_LAYOUT_BUNDLE_ROOT))
from pipeline_paths import (activate as _layout_activate, default_thread_count as _default_thread_count,
                            warn_slow_wsl_mounts as _warn_slow_wsl_mounts)
_layout_activate()
from resource_library.orthology_phylogeny.scripts.orthology_core_assignment import group_table, read_group_table, species_columns
from resource_library.orthology_phylogeny.scripts.phylogeny import alignment_qc, restore_trimmed, trim_input
from resource_library.orthology_phylogeny.scripts.tool_versions import iqtree_completed, resolve_iqtree, version_number


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read_tsv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        if not reader.fieldnames:
            raise ValueError(f'Empty table: {path}')
        return reader.fieldnames, list(reader)


def read_fasta(path):
    records = {}
    name, chunks = None, []

    def save():
        if name is None:
            return
        if name in records or not chunks:
            raise ValueError(f'Duplicate FASTA ID or empty sequence {name} in {path}')
        records[name] = ''.join(chunks)

    with Path(path).open(encoding='ascii') as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                save()
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f'Empty FASTA header in {path}')
                name, chunks = fields[0], []
            elif name is None:
                raise ValueError(f'Sequence before FASTA header in {path}')
            else:
                chunks.append(line.upper())
    save()
    if not records:
        raise ValueError(f'No sequences in {path}')
    return records


def write_fasta(path, records):
    with Path(path).open('w', encoding='ascii', newline='\n') as stream:
        for name, seq in records.items():
            stream.write(f'>{name}\n')
            for start in range(0, len(seq), 80):
                stream.write(seq[start:start + 80] + '\n')


def run_logged(command, logfile):
    with Path(logfile).open('w', encoding='utf-8') as stream:
        stream.write('COMMAND: ' + subprocess.list2cmdline([str(x) for x in command]) + '\n\n')
        stream.flush()
        result = subprocess.run([str(x) for x in command], stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'Command exited {result.returncode}; inspect {logfile}')


def executable(name):
    path = shutil.which(name)
    if not path:
        raise ValueError(f'Required executable not found on PATH: {name}')
    return path


def verified_tree(path, expected):
    from Bio import Phylo

    tree = Phylo.read(path, 'newick')
    names = [tip.name for tip in tree.get_terminals()]
    if len(names) != len(expected) or set(names) != set(expected):
        raise ValueError(f'Tree tips do not match the expected labels: {path}')
    return tree


def build_protein_tree(args, alignment, prefix, logfile, expected, threads, outgroups=()):
    tree = prefix.with_suffix('.treefile')
    checkpoint = prefix.with_suffix('.ckp.gz')
    receipt = prefix.with_suffix('.input.json')
    settings = dict(alignment_sha256=digest(alignment), outgroups=list(outgroups))
    if args.resume and (checkpoint.is_file() or tree.is_file()):
        if receipt.is_file():
            saved = json.loads(receipt.read_text(encoding='utf-8'))
            if saved.get('settings') != settings:
                raise ValueError(f'IQ-TREE alignment or rooting settings changed for {prefix}')
            if iqtree_completed(prefix):
                verified_tree(tree, expected)
                return
            if saved.get('version') != args.iqtree_version:
                raise ValueError(f'IQ-TREE checkpoint {prefix} requires version {saved.get("version")}; '
                                 f'active version is {args.iqtree_version}')
        elif not iqtree_completed(prefix):
            raise ValueError(f'Unsealed legacy IQ-TREE checkpoint {checkpoint}; resume it using its original workflow')
        else:
            verified_tree(tree, expected)
            return
    receipt.write_text(json.dumps(dict(settings=settings, version=args.iqtree_version), indent=2)+'\n', encoding='utf-8')
    command = [args.iqtree, '-s', alignment, '-st', 'AA', '-m', 'MFP', '-B', '1000', '-T', str(threads),
               '-keep-ident', '--prefix', prefix]
    if outgroups:
        command.extend(['-o', ','.join(outgroups)])
    run_logged(command, logfile)
    verified_tree(tree, expected)


def prepare(args):
    orthology = args.orthology.resolve()
    panel = args.panel.resolve()
    inference = orthology / 'inference'
    if not (inference / 'core_consensus.tsv').is_file():
        raise ValueError('No core consensus table; orthology must use benchmark-core assignment')
    if not (inference / 'final_results.txt').is_file():
        raise ValueError('No final OrthoFinder result pointer in saved orthology run')
    result_path = Path((inference / 'final_results.txt').read_text().strip())
    group_table_path = group_table(result_path)
    _, core_rows = read_tsv(inference / 'core_consensus.tsv')
    consensus = {row['orthogroup'] for row in core_rows}
    snapshot = json.loads((panel / 'panel.snapshot.json').read_text(encoding='utf-8'))
    entries = snapshot['proteomes']
    core_species = [entry['species'] for entry in entries if entry.get('orthology_role') == 'benchmark_core']
    target_species = [entry['species'] for entry in entries if entry.get('orthology_role') == 'target']
    outgroups = [entry['species'] for entry in entries if entry.get('orthology_role') == 'reference_outgroup']
    if len(core_species) != 12 or not target_species:
        raise ValueError(f'Expected 12 benchmark core proteomes and at least one configured target; found {len(core_species)} core and {len(target_species)} targets')
    all_species = core_species + target_species + outgroups
    fields, rows = read_group_table(group_table_path, set(all_species))
    group_field = next((key for key in ('OG', 'Orthogroup', 'HOG') if key in fields), None)
    if not group_field:
        raise ValueError('Cannot identify orthogroup ID field in final OrthoFinder table')
    if set(species_columns(fields)) != set(all_species):
        raise ValueError('Final orthogroup table species do not match the sealed three-tier panel')
    minimum_bench = args.minimum_benchmark_presence
    minimum_target = args.minimum_target_presence if args.minimum_target_presence is not None else min(5,len(target_species))
    minimum_total = args.minimum_total_taxa if args.minimum_total_taxa is not None else min(15,minimum_bench+minimum_target)
    if not (1 <= minimum_bench <= len(core_species) and 1 <= minimum_target <= len(target_species)
            and 1 <= minimum_total <= len(core_species) + len(target_species)):
        raise ValueError('Species-tree occupancy thresholds must fit the benchmark and target panel sizes')
    selected = []
    for row in rows:
        og = row[group_field]
        if og not in consensus:
            continue
        if group_field == 'OG' and 'HOG' in row:
            # A root HOG table can contain multiple subclades from one parent OG.
            # Keep them independently identified so their FASTAs cannot overwrite each other.
            og = row['HOG']
        membership = {sp: [member.strip() for member in (row.get(sp) or '').split(',') if member.strip()]
                      for sp in all_species}
        if any(len(membership[sp]) > 1 for sp in core_species + target_species):
            continue
        if sum(bool(membership[sp]) for sp in core_species) < minimum_bench:
            continue
        if sum(bool(membership[sp]) for sp in target_species) < minimum_target:
            continue
        if sum(bool(membership[sp]) for sp in core_species + target_species) < minimum_total:
            continue
        # A multicopy outgroup cannot supply a single-copy tip for this locus.
        for species in outgroups:
            if len(membership[species]) > 1:
                membership[species] = []
        if sum(bool(membership[sp]) for sp in all_species) < 4:
            continue
        selected.append((og, membership))
    if not selected:
        raise ValueError('No orthogroups pass consensus occupancy and strict single-copy criteria')
    out = args.out.resolve()
    if out.exists():
        raise ValueError(f'Output exists; use the run subcommand with --resume for this species-tree project: {out}')
    (out / 'groups').mkdir(parents=True, exist_ok=True)
    sequence_maps = {entry['species']: read_fasta(panel / 'proteomes' / f"{entry['species']}.faa") for entry in entries}
    report = []
    for og, membership in selected:
        records = {}
        for species, members in membership.items():
            if members:
                pid = members[0]
                if pid not in sequence_maps[species]:
                    raise ValueError(f'{og}: OrthoFinder member {pid} missing from {species} prepared proteome')
                records[pid] = sequence_maps[species][pid]
        folder = out / 'groups' / og
        folder.mkdir(exist_ok=True)
        raw = folder / 'input.faa'
        write_fasta(raw, records)
        report.append(dict(orthogroup=og, benchmark_occupancy=sum(bool(membership[sp]) for sp in core_species),
                           target_occupancy=sum(bool(membership[sp]) for sp in target_species),
                           outgroup_occupancy=sum(bool(membership[sp]) for sp in outgroups),
                           taxa=len(records), input=str(raw)))
    with (out / 'groups.tsv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(report[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(report)
    provenance = dict(pipeline_version='1.0',status='prepared', orthology_result=str(result_path), group_table_sha256=digest(group_table_path),
                      core_consensus_sha256=digest(inference / 'core_consensus.tsv'),
                      panel_snapshot_sha256=digest(panel / 'panel.snapshot.json'),
                      group_inputs_sha256={row['orthogroup']:digest(row['input']) for row in report},
                      benchmark_species=core_species, target_species=target_species, outgroups=outgroups,
                      gates=dict(minimum_benchmark_presence=minimum_bench, minimum_target_presence=minimum_target,
                                 minimum_total_taxa=minimum_total, single_copy='at most one protein per included species'),
                      selected_groups=len(report), groups_sha256=digest(out / 'groups.tsv'))
    (out / 'manifest.json').write_text(json.dumps(provenance, indent=2) + '\n', encoding='utf-8')
    print(f'Selected {len(report)} strict single-copy consensus orthogroups -> {out}', flush=True)


def tree_group(folder, args):
    raw = folder / 'input.faa'
    aligned = folder / 'aligned.faa'
    trimmed = folder / 'trimmed.faa'
    tree = folder / 'gene_tree.treefile'
    state_path = folder / 'tree_state.json'
    input_sha = digest(raw)
    if args.resume and state_path.is_file():
        state = json.loads(state_path.read_text(encoding='utf-8'))
        if state.get('input_sha256') != input_sha:
            raise ValueError(f'Input changed since the saved tree run for {folder.name}')
        outputs = {'aligned.faa':aligned,'trimmed.faa':trimmed,'gene_tree.treefile':tree}
        if all(path.is_file() and digest(path)==state.get('outputs_sha256',{}).get(name) for name,path in outputs.items()):
            return folder.name, 'reused'
        raise ValueError(f'Saved tree outputs failed checksum validation for {folder.name}; inspect before retrying')
    raw_sequences = read_fasta(raw)
    if not (args.resume and (folder / 'gene_tree.ckp.gz').is_file()):
        mafft = [args.mafft, '--amino', '--thread', '1', '--localpair', '--maxiterate', '1000', str(raw)]
        result = subprocess.run(mafft, capture_output=True, text=True, encoding='utf-8', errors='replace')
        (folder / 'mafft.log').write_text('COMMAND: ' + subprocess.list2cmdline(mafft) + '\n\n' + result.stderr, encoding='utf-8')
        if result.returncode:
            raise RuntimeError(f'MAFFT failed for {folder.name}; inspect {folder / "mafft.log"}')
        aligned.write_text(result.stdout, encoding='ascii')
        alignment, _, _ = alignment_qc(aligned, raw_sequences, 1, 0.999999)
        if any(alignment[name].replace('-', '') != sequence for name, sequence in raw_sequences.items()):
            raise ValueError(f'MAFFT changed residues for {folder.name}')
        aliases = trim_input(alignment, folder)
        alias_output = folder / 'trimmed_aliases.faa'
        run_logged([args.trimal, '-in', folder / 'trimal_input.faa', '-out', alias_output, '-gappyout'], folder / 'trimal.log')
        restore_trimmed(alias_output, aliases, trimmed)
    alignment_qc(trimmed, raw_sequences, 1, 0.999999)
    build_protein_tree(args, trimmed, folder / 'gene_tree', folder / 'iqtree.log', raw_sequences, 1)
    state=dict(input_sha256=input_sha,outputs_sha256={'aligned.faa':digest(aligned),'trimmed.faa':digest(trimmed),
                'gene_tree.treefile':digest(tree)})
    state_path.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
    return folder.name, 'complete'


def concatenate(project):
    rows = []
    _, groups = read_tsv(project / 'groups.tsv')
    species_order = []
    for row in groups:
        alignment = row['orthogroup']
        seqs = read_fasta(project / 'groups' / alignment / 'trimmed.faa')
        lengths = {len(value) for value in seqs.values()}
        if len(lengths) != 1:
            raise ValueError(f'Unequal sequence lengths in trimmed alignment {alignment}')
        species_order.extend(name.split('__', 1)[0] for name in seqs if name.split('__',1)[0] not in species_order)
        rows.append((alignment, seqs, lengths.pop()))
    concatenated = {sp: [] for sp in species_order}
    for _, seqs, width in rows:
        by_species = {name.split('__',1)[0]: seq for name,seq in seqs.items()}
        for sp in species_order:
            concatenated[sp].append(by_species.get(sp, '-' * width))
    output = {sp: ''.join(parts) for sp,parts in concatenated.items()}
    write_fasta(project / 'concatenated_trimmed.faa', output)
    with (project / 'concatenation.tsv').open('w', encoding='utf-8', newline='') as stream:
        writer=csv.writer(stream,delimiter='\t');writer.writerow(['orthogroup','alignment_length','offset_start_1based','offset_end_1based'])
        offset=1
        for og,_,width in rows:
            writer.writerow([og,width,offset,offset+width-1]);offset+=width
    return output


def write_coalescent_input(folders, output):
    from Bio import Phylo

    species = set()
    with output.open('w', encoding='utf-8', newline='\n') as stream:
        for folder in folders:
            members = read_fasta(folder / 'input.faa')
            tree = verified_tree(folder / 'gene_tree.treefile', members)
            labels = {name: name.split('__', 1) for name in members}
            if any(len(parts) != 2 for parts in labels.values()) or len({parts[0] for parts in labels.values()}) != len(members):
                raise ValueError(f'Gene tree is missing unique species-qualified protein IDs: {folder.name}')
            for tip in tree.get_terminals():
                tip.name = labels[tip.name][0]
                species.add(tip.name)
            newick = io.StringIO()
            Phylo.write(tree, newick, 'newick')
            stream.write(newick.getvalue())
    return species


def run(args):
    project = args.project.resolve()
    manifest_path = project / 'manifest.json'
    if not manifest_path.is_file():
        raise ValueError('Run prepare before run')
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    if manifest.get('groups_sha256') != digest(project / 'groups.tsv'):
        raise ValueError('Prepared group membership changed; prepare a new project')
    for og, expected in manifest.get('group_inputs_sha256',{}).items():
        if digest(project/'groups'/og/'input.faa') != expected:
            raise ValueError(f'Prepared sequence input changed for {og}; prepare a new project')
    if not args.resume and manifest.get('status') == 'complete':
        raise ValueError('Species-tree run is already complete; use a new output directory')
    try:
        from Bio import Phylo  # noqa: F401
    except ImportError as exc:
        raise ValueError('Install Biopython from config/orthology_phylogeny/environment-phylogeny.yml') from exc
    mafft, trimal = executable(args.mafft), executable(args.trimal)
    iqtree, banner = resolve_iqtree(args.iqtree)
    astral3 = Path(args.astral3_jar).resolve() if args.astral3_jar else None
    astral4 = None if astral3 else shutil.which(args.astral4)
    if astral3 and (not astral3.is_file() or not shutil.which(args.java)):
        raise ValueError(f'ASTRAL-III requires a readable jar and Java on PATH: {astral3}')
    if not astral4 and not astral3:
        raise ValueError('Install ASTRAL-IV (`astral4`) or supply --astral3-jar before starting inference')
    args.mafft, args.trimal, args.iqtree = mafft, trimal, iqtree
    args.iqtree_version = version_number(banner, 'IQ-TREE')
    _, groups = read_tsv(project / 'groups.tsv')
    folders = [project / 'groups' / group['orthogroup'] for group in groups]
    manifest['status']='running'
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    statuses=[]
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures={pool.submit(tree_group,folder,args):folder.name for folder in folders}
        for index,future in enumerate(as_completed(futures),1):
            og=futures[future]
            try:
                _,status=future.result()
                statuses.append(dict(orthogroup=og,status=status,error=''))
            except Exception as exc:
                statuses.append(dict(orthogroup=og,status='failed',error=str(exc)))
            print(f'STAGE GENE_TREES {index}/{len(folders)} {og}: {statuses[-1]["status"]}',flush=True)
    with (project/'gene_tree_status.tsv').open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['orthogroup','status','error'],delimiter='\t');writer.writeheader();writer.writerows(statuses)
    failed=[row for row in statuses if row['status']=='failed']
    if failed:
        raise ValueError(f'{len(failed)} gene-tree jobs failed; inspect gene_tree_status.tsv and resume after review')
    concatenated = concatenate(project)
    outgroups = [species for species in manifest['outgroups'] if species in concatenated]
    build_protein_tree(args, project/'concatenated_trimmed.faa', project/'concatenated_tree',
                       project/'concatenated_iqtree.log', concatenated, args.iqtree_threads, outgroups)
    gene_trees=project/'gene_trees.tre'
    species_labels = write_coalescent_input(folders, gene_trees)
    if astral4:
        command=[astral4,'-t',str(args.threads),'-i',gene_trees,'-o',project/'species_tree.astral4.tre']
        run_logged(command,project/'astral4.log')
        species_tree='species_tree.astral4.tre'
        method='ASTRAL-IV'
    else:
        command=[args.java,'-jar',astral3,'-i',gene_trees,'-o',project/'species_tree.astral3.tre']
        run_logged(command,project/'astral3.log')
        species_tree='species_tree.astral3.tre'
        method='ASTRAL-III'
    verified_tree(project/species_tree, species_labels)
    manifest.update(status='complete',gene_tree_count=len(folders),failed_gene_trees=0,
                    gene_trees_sha256=digest(gene_trees),concatenated_alignment_sha256=digest(project/'concatenated_trimmed.faa'),
                    coalescent_method=method,coalescent_tree=species_tree,iqtree_version=args.iqtree_version,
                    concatenated_outgroups=outgroups,
                    coalescent_tree_rooting='unrooted; outgroup tips are retained for downstream rooting',
                    concatenated_tree='concatenated_tree.treefile',group_status_sha256=digest(project/'gene_tree_status.tsv'))
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    print(f'STAGE SPECIES_TREES COMPLETE: {project}',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare')
    for name in ('orthology','panel','out'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--minimum-benchmark-presence',type=int,default=10)
    p.add_argument('--minimum-target-presence',type=int,default=None,help='Default is min(5, number of configured target species)')
    p.add_argument('--minimum-total-taxa',type=int,default=None,help='Default is min(15, benchmark plus minimum target presence)')
    p.set_defaults(func=prepare)
    p=sub.add_parser('run')
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--threads',type=int,default=_default_thread_count(4),
                   help='CPU budget; defaults to the scheduler allocation or up to 4 local CPUs')
    p.add_argument('--iqtree-threads',type=int,default=None,
                   help='IQ-TREE CPU budget; defaults to min(2, --threads)')
    p.add_argument('--mafft',default='mafft')
    p.add_argument('--trimal',default='trimal')
    p.add_argument('--iqtree',help='IQ-TREE 2/3 executable; defaults to iqtree2, iqtree3 or iqtree on PATH')
    p.add_argument('--astral4',default='astral4')
    p.add_argument('--astral3-jar',type=Path)
    p.add_argument('--java',default='java')
    p.add_argument('--resume',action='store_true')
    p.set_defaults(func=run)
    args=parser.parse_args()
    _warn_slow_wsl_mounts(value for value in vars(args).values() if isinstance(value,Path))
    try:
        if args.command=='prepare':
            prepare(args)
        else:
            if args.iqtree_threads is None:
                args.iqtree_threads=min(2,args.threads)
            if args.threads<1 or args.iqtree_threads<1:
                raise ValueError('Thread counts must be positive')
            run(args)
    except (OSError,ValueError,RuntimeError,KeyError) as exc:
        parser.exit(1,f'ERROR: {exc}\n')


if __name__=='__main__':
    main()
