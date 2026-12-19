# Integrin-adhesome workflow 1.0

Identify candidate adhesome-associated proteins, import external evidence for their exact sequences, and produce a family audit. Target runs can add orthology and optional trees. Calibration and validation runs evaluate the annotation and audit against their own labels.

## Quick start

Use Bash on Linux or WSL2. Run these commands from `Thesis/integrin_adhesome_analysis`.

~~~bash
make prepare
conda activate adhesome-workflow-v1
python -B main/run_pipeline.py --help
~~~

`make prepare` uses Conda, Mamba or Micromamba to create the environment when needed and runs a dataset-free readiness check. On managed HPC, load the tools at your site first and use `make prepare USE_ACTIVE_ENV=1`.

For a target run, supply complete protein FASTAs, a [target configuration](config/targets.example.json), and matching reference proteomes. The [input checklist and first-run commands](docs/WORKFLOW.md#prepare-inputs) show where to put these files. The first analysis pass writes a candidate FASTA for external predictions. Resume that run with the returned files to finish the annotation and audit.

## Find the right guide

Use the [Jupyter workflow notebook](main/adhesome_workflow.ipynb) for an interactive entry point with the library inventory, input configuration, run controls and result previews. Open it with a kernel in the installed workflow environment.

| Guide | What it covers |
| --- | --- |
| [Workflow](docs/WORKFLOW.md) | Start and resume a run, return external evidence, replay an audit, generate reports or run optional phylogeny |
| [Manual](docs/MANUAL.md) | Evidence, family assignment, resources, report denominators and output interpretation |
| [Maintenance](docs/MAINTENANCE.md) | Diagnose failures, verify checkpoints, update resources and check a deployment |
| [Standalone classifier](resource_library/adhesome_ml/README.md) | Train and evaluate separately or predict from raw protein FASTA |
| [Independent family phylogeny](../independent_family_phylogeny/README.md) | Use a separately prepared family library to build trees |
| [Candidate motif network](../candidate_motif_network/README.md) | Review candidate-specific motif and evolutionary evidence |

## Main outputs

- `handoff/external_candidates.faa` and `handoff/hypotheses.tsv` contain the sequences and supported or provisional Stage 1 hypotheses. A protein may have more than one family hypothesis.
- `annotation/motifs/adhesion_motif_annotations_by_family/` contains accepted, context-specific motif loci and an index.
- `downstream/final/Stage_2_output.xlsx` and `audited_family_assignments.tsv` contain the family audit. The default Stage 2 profile is `calibrated_v1` with the expanded family library.
- `posthoc_refinement/` contains proposals and flags for review. Calibration and validation reports appear under the corresponding branchâ€™s `reports/` directory.

The [architecture review](docs/WORKFLOW.md#final-architecture-audit-and-calibration-homologue-recovery) can review an existing audit using literature-linked references, curated profiles and observed architectures.
