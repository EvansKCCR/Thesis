# Run independent family phylogeny

Run these commands from `Thesis/independent_family_phylogeny` in Linux or WSL2. For file definitions, see the [manual](MANUAL.md). For checkpoint recovery and troubleshooting, see [maintenance](MAINTENANCE.md).

## Prepare and verify input

Set up the [standalone environment](../environment.yml) as shown in the [quick start](../README.md). Real inference requires a prepared library with its manifest and tip tables.

For each requested family, enter the relevant IDs from your own inference in `families.json`. Provide its OrthoFinder `Results_*` directory with `Orthogroups/Orthogroups.tsv` and the source group FASTAs under `Orthogroup_Sequences/`.

~~~bash
python -B prepare_library.py \
  --results /path/to/OrthoFinder/Results_run --out library_from_run

python -B check_library.py --library library_from_run
~~~

Use a new destination for a new input selection. To build from saved homology and audit outputs, see the [reconciliation guide](../../reconciliation/docs/WORKFLOW.md).

## Plan and run trees

Plan the command first. `--family` may be repeated to select a subset from your library.

~~~bash
python -B run_phylogeny.py --library library_from_run --run-name my_trees \
  --mafft-threads 4 --iqtree-threads 2
~~~

When the plan is correct, run the same command with `--execute`.

~~~bash
python -B run_phylogeny.py --library library_from_run --run-name my_trees \
  --mafft-threads 4 --iqtree-threads 2 --execute
~~~

Each family runs independently and sequentially. The default method is MAFFT E-INS-i, trimAl `-gappyout` and IQ-TREE ModelFinder with 1,000 ultrafast bootstraps. The runner records its seed, tool commands and selected input sequences. Use `--iqtree-threads AUTO` for automatic selection, or an explicit CPU budget on shared nodes.

| Option | Use it to |
| --- | --- |
| `--alignment localpair` | Use MAFFT L-INS-i |
| `--trim gt02` | Keep columns at the configured 0.2 occupancy threshold |
| `--stop-after align` or `--stop-after trim` | Inspect the alignment or retained columns before tree inference |
| `--exclude-panel validation` | Omit the mixed control panel when it is present |
| `--family FAMILY` | Select only named prepared families |

Choose a new `--run-name` when changing the sequence selection or scientific settings. Review `results/my_trees/run_status.json` and each family's `tree.complete.json`. A treefile can appear while inference is still in progress.

## Resume or extend an analysis

After confirming the previous driver has exited, repeat its command with `--resume` and the same library, run name and scientific settings. To finish a different family first, use `--family` to select those jobs. Return to the interrupted family with the same configuration. See [checkpoint recovery](MAINTENANCE.md#outputs-and-retrying-locally).

Use `prepare_library.py --append` only to add new configured families from the exact same verified source inference. The [queue runner](../run_queued_families.py) can wait for an existing batch before launching a configured extension. Inspect its plan with `--queue PATH`. Add `--execute` only once the queue and source paths are correct.

## Annotate branches from saved orthology evidence

~~~bash
python -B annotate_branches.py \
  --run-dir results/my_trees \
  --library library_from_run \
  --orthofinder-results /path/to/OrthoFinder/Results_run \
  --out results/my_trees_branch_evidence
~~~

The annotator uses native orthology and duplication tables from the same inference used to prepare the library. `--skip-incomplete` records and skips missing trees. Use `--rooted` only when the supplied trees already have justified roots. The [manual](MANUAL.md#output-formats-and-branch-evidence) explains the split counts and their interpretation.
