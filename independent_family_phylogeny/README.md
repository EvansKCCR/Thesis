# Independent family phylogeny

This bundle prepares and runs family-level MAFFT–trimAl–IQ-TREE analyses independently of the main adhesome workflow. I use it to investigate candidate relationships within selected protein families while preserving source orthogroup membership and sequence provenance.

The original prepared panel covers 15 families and 51 orthogroups. This describes the local panel; a fresh clone requires a prepared library and its manifest before inference. Generated alignments and trees are not included release results.

## Start with a plan

From this directory, with a prepared library available:

```bash
python -B check_library.py
python -B run_phylogeny.py
```

The runner plans by default. External programs run only when `--execute` is supplied. Check the planned inputs and thread settings before execution. MAFFT, trimAl and IQ-TREE must be available; optional branch-evidence annotation also requires Biopython.

## Guides

- [Manual](docs/MANUAL.md): datasets, provenance, outputs and interpretation.
- [Workflow](docs/WORKFLOW.md): environment, inference, queueing and branch annotation.
- [Maintenance](docs/MAINTENANCE.md): checkpoint recovery and alignment diagnostics.

Use `results/<run-name>/<family>/tree.complete.json` to confirm completion. An existing treefile alone does not establish that model selection, tree search and support estimation have finished. Resume according to the saved checkpoints rather than launching a second driver against the same output.

The [reconciliation adapter](../reconciliation/docs/WORKFLOW.md) prepares new family inputs from completed homology and audit outputs. It preserves those decisions; phylogenetic placement remains additional evidence for interpretation.
