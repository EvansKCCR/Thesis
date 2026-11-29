# Integrin-adhesome workflow 1.0

This workflow supports the evidence-based identification and annotation of adhesome-associated proteins. I have kept the analysis modular so that candidate recruitment, external evidence, family assignment and downstream analyses can be inspected and resumed separately.

The maintained Stage 2 profile is **`calibrated_v1`**, using the expanded family and family-identity libraries. Target proteomes and reference panels are user-specified; the workflow is not restricted to a fixed set of schistosome species.

## Analysis pathway

1. **Recruit candidates.** Stage 1 combines domain and homology evidence, retains supported and provisional family hypotheses, and exports FASTA files for external analysis.
2. **Return contextual evidence.** Resume with matching CDD, topology and localization results. Motif annotation uses compatible family, domain and regional context, with per-family exports.
3. **Assign and audit families.** Evidence gates resolve specific or broad assignments and retain unresolved cases with their reasons. Post hoc refinement reassesses unresolved candidates and flags conflicting supported assignments; proposals remain separate from the original audit.
4. **Extend target analysis.** Target runs support orthology and the post hoc orthogroup calibrator assessment. Candidate phylogeny is optional. Calibration and validation branches complete their audits and reports without mainstream orthology or phylogeny.

Supported calls depend on the available sequence and contextual evidence, not on experimental annotation. Missing evidence, failed evidence gates and no qualifying match remain distinct.

## Prepare the environment

Run commands from this directory:

```bash
make info
make prepare
conda activate adhesome-workflow-v1
python -B main/run_pipeline.py --help
python -B main/adhesome_workflow.py --help
```

On module-managed HPC, load the required environment and run `make prepare USE_ACTIVE_ENV=1`. Use the scheduler allocation for the thread budget. Preparation checks the installation without launching analysis.

## Documentation

| Guide | Contents |
| --- | --- |
| [Manual](docs/MANUAL.md) | Scientific scope, evidence policies, resources and interpretation |
| [Workflow](docs/WORKFLOW.md) | Input preparation, commands, external handoffs, audits and reports |
| [Maintenance](docs/MAINTENANCE.md) | Recovery, resource updates and diagnostics |
| [Standalone classifier](resource_library/adhesome_ml/README.md) | Raw FASTA prediction using calibration-derived features |

## Repository layout

| Directory | Role |
| --- | --- |
| `main/` | Workflow and reporting entry points |
| `maintenance/` | Explicit maintenance and recovery utilities |
| `config/` | Family rules, motif rules, input registration and environment specifications |
| `resource_library/` | Shared implementations and reusable scientific resources |
| `validation/` | Labelled controls and calibration resources used by the analysis |
| `docs/` | Operating documentation |

The two root Python entry points are compatibility loaders. For normal use, follow the commands under `main/` rather than entering component directories. Raw inputs, returned evidence and generated runs retain their configured paths and are not release outputs.

The Random Forest classifier remains a **standalone tool**. It can scan raw FASTA without Stage 1 using a locally prepared calibration context package. It does not replace the main audit. The separate [family phylogeny bundle](../independent_family_phylogeny/README.md) and [candidate motif library](../candidate_motif_network/README.md) also have their own execution and evidence policies.
