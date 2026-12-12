# Independent family phylogeny

Prepare and run MAFFT, trimAl and IQ-TREE on selected OrthoFinder groups. You can combine groups into a family tree and retain each sequence's source group and tip metadata.

## Start here

From `Thesis/independent_family_phylogeny`, create or activate the environment and check the installation.

~~~bash
conda env create -f environment.yml
conda activate independent-family-phylogeny
python -B run_phylogeny.py --dry-run --clean-state
~~~

A fresh clone needs a prepared library. Start with your own OrthoFinder `Results_*` directory or create a library using the [candidate reconciliation workflow](../reconciliation/docs/WORKFLOW.md). Orthogroup IDs belong to the inference that produced them. Review `families.json` against your results before preparing inputs.

The [workflow guide](docs/WORKFLOW.md) shows preparation, planning, inference and branch annotation. Use the [manual](docs/MANUAL.md) to interpret tips and branch evidence, and [maintenance](docs/MAINTENANCE.md) to recover a run or diagnose an alignment problem.
