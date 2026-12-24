# Integrin-adhesome workflow 1.0

Identify candidate adhesome-associated proteins, import external evidence for their exact sequences, and produce a family audit. Target runs can add orthology and optional trees. Calibration and validation runs evaluate the annotation and audit against their own labels.

After a completed target audit, the optional [molecular reconstruction and weighted evidence workflow](docs/WORKFLOW.md#molecular-systems-reconstruction-and-evidence-weighting) connects post-hoc and architecture review with curated functional tiers, molecular network projection and requirement-level computational scoring.

## Features

- Resume candidate annotation after external CDD, topology and localization predictions have been returned. The workflow exports standardized CDD evidence and context-specific, per-family motif annotations, including evolutionary variants.
- Expand the reference proteome panel, infer orthology and optionally prepare orthogroup or family phylogenies. The family audit can complete independently of tree inference.
- Review unresolved and divergent protein-family assignments with literature-informed architecture profiles, diagnostic Pfam/CDD signatures and curated family references.
- Reconstruct molecular networks using the curated 98-template reference registry and candidate-specific functional tiers, architectures and molecular contexts.
- Weight node evidence using 40 architecture, 35 functional-domain and 25 functional-sequence/catalytic-motif points. Report endpoint support and pair-specific compatibility separately, with evidence coverage and a consolidated requirement ledger.
- Reuse shared HMM indexes, sequence and annotation resources, indexed motif exports and checksum-verified stage checkpoints. Control the CPU allocation and limit the proposed network size for larger workloads.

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
| [Maintenance](docs/MAINTENANCE.md) | Diagnose failures, recover checkpoints and maintain shared resources |
| [Standalone reciprocal BLASTP](../homology_retrieval/RBH_README.md) | Search complete target proteomes with the bundled calibration-positive panel or a custom reference library |
| [Candidate reconciliation](../reconciliation/docs/WORKFLOW.md) | Combine saved reciprocal BLASTP evidence with the target audit to prepare phylogeny inputs |
| [Standalone classifier](resource_library/adhesome_ml/README.md) | Train and evaluate separately or predict from raw protein FASTA |
| [Independent family phylogeny](../independent_family_phylogeny/README.md) | Use a separately prepared family library to build trees |
| [Candidate motif network](../candidate_motif_network/README.md) | Review candidate-specific motif and evolutionary evidence |

## Main outputs

- `handoff/external_candidates.faa` and `handoff/hypotheses.tsv` contain the sequences and supported or provisional Stage 1 hypotheses. A protein may have more than one family hypothesis.
- `annotation/motifs/CDD_hits.tsv` contains the standardized returned CDD domain hits.
- `annotation/motifs/adhesion_motif_annotations_by_family/` contains accepted, context-specific motif loci and an index.
- `downstream/final/Stage_2_output.xlsx` and `audited_family_assignments.tsv` contain the family audit. The default Stage 2 profile is `calibrated_v1` with the expanded family library.
- `posthoc_refinement/` contains proposals and flags for review. Calibration and validation reports appear under the corresponding branchâ€™s `reports/` directory.

The [architecture review](docs/WORKFLOW.md#final-architecture-audit-and-calibration-homologue-recovery) can review an existing audit using literature-linked references, curated profiles and observed architectures.

## Molecular reconstruction and evidence weighting

After annotation, orthology and audit, reuse the exact candidate FASTA and the available context files. The CDD hit table and per-family motif directory are produced during the annotation resume stage.

~~~bash
python -B main/adhesome_workflow.py post-analysis \
  --audit runs/annotation/downstream/final/Stage_2_output.xlsx \
  --fasta runs/handoff/external_candidates.faa \
  --evidence-fasta runs/handoff/external_candidates.faa \
  --cdd runs/annotation/motifs/CDD_hits.tsv \
  --motifs runs/annotation/motifs/adhesion_motif_annotations_by_family \
  --topology returned/context/deeptmhmm_predicted_topologies.3line \
  --out runs/molecular_reconstruction --threads 4
~~~

Adjust paths to your run layout. The audit and candidate FASTA are required. Supply the domain, motif and topology files when available. A manually reviewed candidate library can also be supplied using `--reviewed`.

The post-analysis creates the reviewed and classified candidate tables, node and proposed edge libraries, `weighted_node_library.csv`, `weighted_edge_library.csv` and `requirement_assessment_ledger.jsonl`. Use `--resume` to continue completed stages, `--stop-after network` to inspect the proposed network before scoring, or `--assessment-cache PATH` to share the assessment cache across sequential runs. See the [workflow guide](docs/WORKFLOW.md#molecular-systems-reconstruction-and-evidence-weighting) for the complete input and output specification.

Post-analysis works with any species represented in the current audit. Repeat `--species "Species name"` to select a subset, or omit it to use all species. The current audit supplies orthogroup membership automatically. Use `--orthology PATH` to explicitly reconcile it with the current candidate report.

### Orthogroup consensus network

After the post-analysis network stage has completed, transfer reference-family relationships to the current orthogroups and evaluate candidate-specific compatibility:

~~~bash
python -B main/adhesome_workflow.py consensus-network \
  --post-analysis runs/molecular_reconstruction \
  --fasta runs/handoff/external_candidates.faa \
  --out runs/orthogroup_consensus
~~~

The two consensus tables and `consensus_report.json` use the current species, orthogroups and reviewed assignments. Completed categorical requirement observations are reused when available. See the [consensus workflow](docs/WORKFLOW.md#orthogroup-consensus-network) for evidence inputs and interpretation.
