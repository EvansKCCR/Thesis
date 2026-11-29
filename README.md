# Schistosoma integrin-adhesome analysis

This repository was developed to support the evidence-based reconstruction and annotation of adhesome-associated proteins in schistosomes. The aim is to retain informative candidates while distinguishing specific protein-family assignments from broader domain evidence and unresolved hypotheses.

The main workflow combines candidate recruitment, contextual annotation, family assignment and post hoc review. Related tools support homologue retrieval, independent family phylogeny, functional motif interpretation and sequence-based machine learning. Each tool has a defined input and output, so analyses can be run independently and reconciled when required.

## Choose a workflow

| Workflow | Purpose | Start here |
| --- | --- | --- |
| Integrin-adhesome analysis | Recruit candidates, return external evidence, assign families and audit results | [Main workflow](integrin_adhesome_analysis/README.md) |
| Homology retrieval | Discover homologues and evaluate reciprocal BLASTP support | [Homology guide](homology_retrieval/RBH_README.md) |
| Independent family phylogeny | Prepare and run MAFFT–trimAl–IQ-TREE analyses | [Phylogeny guide](independent_family_phylogeny/README.md) |
| Post hoc family refinement | Reassess unresolved assignments and flag conflicting domain evidence | [Refinement guide](schisto_pfam_cdd_reclassify/README_local_Pfam_CDD_reclassification.md) |
| Candidate motif evidence | Interpret motifs using domains, sequence regions, topology and optional evolutionary alignment context | [Motif guide](candidate_motif_network/README.md) |
| Standalone classifier | Predict adhesome membership and provisional families from raw protein FASTA | [Classifier guide](integrin_adhesome_analysis/resource_library/adhesome_ml/README.md) |

The [reconciliation adapter](reconciliation/docs/WORKFLOW.md) connects completed homology and audit outputs to independent phylogenetic inputs while preserving their source decisions.

## Getting started

Clone the repository and enter the main workflow directory:

```bash
git clone https://github.com/EvansKCCR/Thesis.git
cd Thesis/integrin_adhesome_analysis
make info
make prepare
conda activate adhesome-workflow-v1
python -B main/run_pipeline.py --help
```

The environment helper supports Linux, WSL and module-managed HPC systems. On HPC, load the required environment and use `make prepare USE_ACTIVE_ENV=1`. Preparation does not launch a biological analysis. Supply the input proteomes and reference panel described in the [workflow guide](integrin_adhesome_analysis/docs/WORKFLOW.md) before starting a run.

## How I interpret the evidence

Sequence similarity, domain architecture, diagnostic motifs and compatible biological context support computational family assignments. A high-confidence assignment requires the relevant family gates to pass. Lack of experimental annotation does not, by itself, reduce that assignment's confidence.

Adhesome membership, exact protein identity, orthology and interaction compatibility are distinct questions. The outputs retain these distinctions, including missing evidence, conflicting evidence and no qualifying match. Calibration and validation remain separate; performance on a labelled control panel should be interpreted within that panel's composition and overlap.

## Public release

This repository contains the maintained source code, configuration, reusable scientific libraries and operating documentation. Internal regression tests, fixtures, trial outputs and machine-specific trained-model packages are retained locally. Published CI checks source integrity, Python syntax and command-line entry points without running biological analyses.

Scientific calibration resources used by the workflow are distinct from software test fixtures. Keep the supplied resource provenance when updating them. Raw proteomes, returned predictions and generated results must be supplied or produced in your own workspace; cloning the repository does not reproduce a completed analysis.

For questions or reproducible problems, please [open an issue](https://github.com/EvansKCCR/Thesis/issues) with the command, software versions and relevant log excerpt. We welcome corrections that improve the biological interpretation and reproducibility of the workflow.

See the [license](LICENSE) for the repository terms. External databases and programs retain their respective terms and citation requirements.
