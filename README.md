# Schistosoma integrin-adhesome analysis

This toolkit identifies and annotates candidate adhesome-associated proteins in schistosomes. The main workflow accepts user-selected protein proteomes and combines sequence similarity, domain architecture and contextual evidence to report supported, provisional and unresolved family assignments. It also reconstructs candidate molecular networks from reviewed annotations and evaluates the computational evidence for individual proteins and proposed relationships. To replicate the Schistosoma adhesome reconstruction analysis, find the input files [here](https://drive.google.com/drive/folders/1H74cM8NYGQBeInISOukI-E6RoJHMwtt4?usp=sharing).

## Start here

Follow the [main workflow quick start](integrin_adhesome_analysis/README.md) to install the tools, prepare your inputs and export candidates for external annotation. The software runs on Linux, WSL2 and single-node HPC jobs.

~~~bash
git clone https://github.com/EvansKCCR/Thesis.git
cd Thesis/integrin_adhesome_analysis
~~~

A fresh clone provides the software, reusable resources and evaluation assets shipped with the release. You supply the target and reference proteomes and the external predictions for your sequences. Example run directories throughout the guides are created by the commands shown.

## Choose a tool

| Tool | Use it when you want to |
| --- | --- |
| [Integrin-adhesome workflow](integrin_adhesome_analysis/README.md) | Recruit candidates, import external evidence, annotate families and audit the results |
| [Jupyter workflow notebook](integrin_adhesome_analysis/main/adhesome_workflow.ipynb) | Configure and launch the integrated stages from one notebook |
| [Reciprocal BLASTP](homology_retrieval/RBH_README.md) | Search target proteomes using the bundled 235 human calibration positives or your own references and report recovery by species |
| [Independent family phylogeny](independent_family_phylogeny/README.md) | Build trees for selected orthogroups or family groupings |
| [Candidate motif network](candidate_motif_network/README.md) | Evaluate motif loci and evolutionary context for candidate interactions |
| [Post hoc family refinement](schisto_pfam_cdd_reclassify/README_local_Pfam_CDD_reclassification.md) | Review unresolved assignments and flag conflicting domain evidence in a saved audit |
| [Molecular reconstruction and evidence weighting](integrin_adhesome_analysis/docs/WORKFLOW.md#molecular-systems-reconstruction-and-evidence-weighting) | Review architectures, assign functional tiers, reconstruct molecular networks and assess node, endpoint and pair-specific evidence |
| [Standalone classifier](integrin_adhesome_analysis/resource_library/adhesome_ml/README.md) | Predict adhesome membership and provisional families from protein sequences |
| [Candidate reconciliation](reconciliation/docs/WORKFLOW.md) | Combine saved homology and audit evidence into an independent phylogeny input library |

## Interpret results

The reports distinguish family assignment, exact protein identity, orthology and proposed interaction evidence. Treat confidence labels as support at the stated level. An orthogroup benchmark evaluates group reconstruction, while the calibration and validation reports evaluate candidate and family calls on their labelled cohorts.

The standalone reciprocal BLASTP recovery report separates strict reciprocal hits, hits to curated sequences added to the reverse-search database, and ambiguous matches. The denominator is the labelled query panel. [Read the recovery guide](homology_retrieval/RBH_README.md#positive-control-recovery)

The molecular reconstruction uses a curated registry of 98 mechanistic templates, with separate node, endpoint and pair-feature assessments. Its weighted tables and requirement-assessment ledger preserve divergent architectures, conditional molecular mechanisms, evidence coverage and unresolved observations. The resulting network represents a computational blueprint for subsequent biological investigation.

## Support and licensing

Report a reproducible problem with the command, software versions, stage name and relevant log excerpt. Share only inputs you have permission to disclose. [Open a GitHub issue](https://github.com/EvansKCCR/Thesis/issues)

Repository terms are in the [license](LICENSE). External databases and programs retain their own terms and citation requirements.
