# Independent family phylogeny: maintenance and recovery

See [MANUAL.md](MANUAL.md) for data/evidence contracts and [WORKFLOW.md](WORKFLOW.md)
for local setup and normal runs.

## Outputs and retrying locally

Runtime outputs will be created only when you execute the runner:

```text
results/<run-name>/<family>/
  selected_input.fasta
  run_config.json
  aligned.fasta
  trimmed.fasta
  tree.treefile
  tree.contree
  tree.iqtree
  tree.log
  align.command.json / trim.command.json / tree.command.json
  align.stderr.log / trim.stderr.log / tree.stderr.log
  align.complete.json / trim.complete.json / tree.complete.json
```

IQ-TREE may also emit its normal checkpoint/support files. Overall requested
family status is in `results/<run-name>/run_status.json`. A family failure is
reported, the remaining families are attempted, and the runner returns nonzero
if any requested family failed.

To resume after an interruption or failure, **repeat your exact original
command**, optionally adding `--resume`, with the same options and run name.
Activate the same environment that created the saved checkpoints. Completed
stages are checked and reused; unfinished IQ-TREE work reuses its native
checkpoint files. If model selection stopped before `tree.ckp.gz` was created,
`tree.model.gz` retains completed model evaluations; the interrupted model and
some initial setup can repeat. Unfinished MAFFT/trimAl stages lack native
checkpoint recovery and would be retried. If you change input data, tool binaries
or settings after completing a stage, choose a new run name. There is no
automatic backup generation.

For example, resume the run shown in the workflow guide:

~~~bash
python -B run_phylogeny.py --library library_from_run --run-name my_trees \
  --mafft-threads 4 --iqtree-threads 2 --execute --resume
~~~

Completed stages have their own integrity checks. Inspect `run_status.json` and each family's completion receipt to see what remains. The runner preserves legacy completed tree fingerprints where supported and records retries in the existing command and log files.

See the IQ-TREE [checkpoint and model-selection documentation](https://iqtree.github.io/doc/Command-Reference)
for native `.ckp.gz` / `.model.gz` recovery. Do not add `--redo` or `-mredo` to a
resume command: those options invalidate the corresponding recovery behaviour.


## Prepare from another inference

Confirm the group IDs in `families.json` against the new source before preparing another library.

```bash
python -B prepare_library.py \
  --results /path/to/OrthoFinder/Results_new \
  --out /path/to/new_family_library
python -B run_phylogeny.py --library /path/to/new_family_library
```

Preparation only reads the supplied results and exports selected inputs. It
refuses to overwrite an existing library. To verify against the original source
after moving between Windows and WSL, supply its local path explicitly:

```bash
python -B check_library.py --library /path/to/new_family_library \
  --source-results /path/to/OrthoFinder/Results_new
```


## Alignment failures and membership safeguards

A successful trimAl exit still needs to pass alignment QC. Verify membership after trimming. An all-gap row can cause trimAl to remove a sequence, and the runner stops when the IDs change. Review the retained alignment and source sequence. Record any intended change to sequence selection or trimming in a new run configuration.

Non-converged UFBoot checks can extend tree search repeatedly. A running CPU
process and a newer native checkpoint distinguish slow computation from an old
log that simply has not flushed another iteration. Logged time-left estimates
are provisional and can change after a new best tree or convergence test. A
partial `.treefile` is not a final supported result. Preserve native checkpoints
and do not add `--redo` or `-mredo` when recovering original work.

## Integrity and synthetic checks

```bash
python -B check_library.py
python -B -m unittest discover -s tests -p 'test_*.py'
```

The public release excludes local test fixtures. When you have them, the test command uses synthetic inputs.

The library check reads hashes, identifiers, tip metadata and optional source
membership; it runs no alignment or inference. Tests use synthetic fixtures;
Biopython-dependent skips must be reported. `run_phylogeny.py` and
`run_queued_families.py` plan commands unless `--execute` is supplied.
`annotate_branches.py` is a real post-processing operation when invoked normally.

## Directory upkeep

Operational documentation is centralized in three files under docs/. The root
README is an index. Preserve all prepared `library/` files, `families.json`,
`pending_families.json`, lock files, source caches, stage receipts and all analysis
results, including failed-run diagnostics, native model/tree checkpoints and
user-managed `MEGA_analysis/` projects. An empty lock file is not evidence of
an active process, nor proof that a lock can be deleted safely.

The 1 November 2026 documentation cleanup does not rename scripts, change the
15-family/51-orthogroup selection, alter QC or restart a run. Stale prose saying
that no analyses had ever run was replaced by procedures that refer to current
completion receipts. No backups or copies of research runs were created.
