# Maintain and troubleshoot the integrin-adhesome workflow

Use the [workflow guide](WORKFLOW.md) for analysis commands and the [manual](MANUAL.md) for evidence and output interpretation. Run maintenance commands from `Thesis/integrin_adhesome_analysis` in the workflow environment.

## Protect reusable analyses

Keep raw and prepared FASTAs, returned predictor files, GFF and gene maps, reference libraries, saved manifests, logs and native tool checkpoints at their recorded paths. Preserve the original tool versions and input hashes when recovering an incomplete stage. Use a separate output directory for each concurrently running analysis.

Audit replay reuses annotation and orthology evidence. Newly added Pfam models require a new scan. Changes to the reference panel or orthology settings require new inference. Changes to rules or source evidence should be reflected in the relevant downstream analysis and its manifests.

## Troubleshooting guide

| Symptom | Check and appropriate response |
| --- | --- |
| Missing `handoff/workflow_manifest.json` | Ensure Stage 1 reached handoff. Isolated runs use `<run>/<branch>/handoff/`. Pass that directory or select the run root with `--branch`. |
| Missing `annotation/workflow_manifest.json` or `recovery.json` | Inspect the corresponding branch status and log to identify the unfinished stage. |
| Undefined gene mapping or invalid protein FASTA | Supply a matching gene map or valid header convention and amino acid sequences. Transcript FASTAs must be replaced with matching protein FASTAs. |
| Missing CDD, topology or motif context | Confirm that the returned files match the handoff sequences. Run the annotation stage with the correct returned directory. |
| OrthoFinder checkpoint requires version 3.1.5 or NumPy compatibility | Restore OrthoFinder 3.1.5 and `numpy>=1.26.4,<2.5` before recovering the saved run. |
| IQ-TREE exits with a nonzero status | Inspect the exact command, stderr and alignment logs. Adjust CPU allocation only when the failure indicates a resource problem. |
| Excessive gaps, insufficient informative sites or changed alignment identifiers | Review alignment QC, trimming, sequence membership and transport-ID mappings. |
| Optional phylogeny or benchmark fails | The completed audit is independently usable. Review the optional stage status and recover that stage when appropriate. |
| Post-analysis cannot publish an output | Close any application reading the affected output file and resume the same post-analysis command. |
| No eligible network nodes | Review the classified candidate table and available family and architecture evidence. The workflow preserves the candidate cohort and publishes empty network tables. |
| Slow execution on WSL-mounted storage | Use a Linux-native filesystem or HPC scratch for large FASTAs, intermediate inference and cache files. |
| Large proposed network | Use `--stop-after network` and, when needed, set an explicit `--max-proposed-edges` resource budget. |

### Recover completed work

Repeat a stopped Stage 1 command with `--resume`. Use `resume --retry-failed` for a failed annotation that has not published motif output. Once downstream inference has started, recover it in place.

~~~bash
python -B main/adhesome_workflow.py recover \
  --run runs/downstream --threads 4 --iqtree-threads 2
~~~

For a prepared candidate tree project, retry incomplete groups in the same project.

~~~bash
python -B resource_library/orthology_phylogeny/scripts/phylogeny.py run \
  --project runs/candidate_trees --threads 4 --iqtree-threads 2 \
  --resume --retry-failed
~~~

Use `--hog GROUP_ID` to select a particular group. Certain historical recovery routes can retain earlier attempts in archive directories. The verified tree retry command above uses the existing checkpoint in place. See the [workflow recovery guide](WORKFLOW.md#recover-an-interrupted-run).

## Pfam and component-reference resources

The active merged Pfam library is `resource_library/detection/databases/pfam/adhesome_v1.0.hmm`. Its metadata records the models, split-library checksums and thresholds. The additive HMM library is retained separately as `adhesome_v1.0.additions.hmm`.

The workflow builds shared HMMER indexes in `~/.cache/schisto-adhesome/hmmer`, or under `$XDG_CACHE_HOME` when configured. Set `SCHISTO_HMM_CACHE` to a writable persistent directory to reuse indexes across sequential runs and branches. Reference FASTAs and rule configurations are read from their shared locations. Their source paths and checksums are recorded with the analytical evidence.

To expand the detection library from reviewed rule-required accessions, use the supplied builder.

~~~bash
python -B maintenance/expand_detection_pfam_library.py
~~~

The builder retrieves missing Pfam profiles, preserves the existing model versions and thresholds, and maintains the merged library and its metadata. To rebuild the main library from an already supplied complete HMM source:

~~~bash
python -B resource_library/detection/build_adhesome_pfam_library.py \
  --pfam-hmm resource_library/detection/databases/pfam/source_v1.0/combined_source.hmm
~~~

To expand the curated component-reference panel, use a separate output directory.

~~~bash
python -B resource_library/detection/expand_component_references.py \
  --base resource_library/detection/references/adhesome_v1.0 \
  --crosswalk config/detection/adhesome_component_crosswalk.csv \
  --out reference_panel_updated --repair-identity --workers 4
~~~

Preserve accession and taxon identity, reference source metadata, and the relationship between forward and reciprocal search panels.

### Update the standalone reciprocal BLASTP panel

Add queries under `homology_retrieval/reference_fasta/calibration_positive_controls/` from the repository root. Keep `reference_manifest.tsv` in sync when adding or correcting labelled controls. Run the standalone input check, then use a fresh output directory for the updated library. [Panel format and commands](../../homology_retrieval/RBH_README.md#positive-control-recovery)

### Refresh saved detection evidence

Reclassify completed detection outputs under updated family rules using a new destination.

~~~bash
python -B resource_library/detection/scripts/refresh_detection_evidence.py \
  --detection /path/to/completed/detection \
  --out runs/detection_reclassified
~~~

Add `--reference-set resource_library/detection/references/adhesome_v1.0 --cpu 4` to deliberately refresh forward and reciprocal homology searches while retaining compatible domain scans. Export the refreshed detection using `main/adhesome_workflow.py start --detection PATH` to a new handoff. Changes to the Pfam model library require new sequence scans to recover the additional domain observations.

## Maintain annotation and motif resources

Keep the canonical family rules and family identity rules in `config/annotation/`. Preserve their domain alternatives, naming, exclusion predicates and parent-family relationships. The independent architecture-review library includes canonical references, curated family profiles and divergent architectures. Its source provenance and family-specific CDD signatures support interpretation of candidate architectures.

Keep the motif definitions, contextual requirements, evolutionary variant register and source aliases together in `config/motif_annotation/`. Re-run annotation into a new directory after changing these resources. The annotation stage publishes standardized `CDD_hits.tsv` and indexed `adhesion_motif_annotations_by_family/` exports under `annotation/motifs/`.

For the optional standalone classifier, keep the feature resources and model receipts together. Reprepare the contextual evidence bank from the matching calibration model and sources when its feature builders change. The main target workflow uses the evidence-based audit.

## Maintain the molecular reconstruction

The consolidated [reference registry](../config/post_analysis/reference_registry.json) contains the curated mechanistic templates, family tiers, molecular roles, requirement definitions and literature provenance. Preserve stable template and requirement identifiers when expanding the catalogue. Use `--registry PATH` to select a revised curated registry.

The post-analysis reads the completed audit or reviewed candidate library, matching FASTA, and available domain, topology and motif evidence. It produces the reviewed and classified candidate library, node and proposed edge tables, weighted tables, and requirement-level ledger.

Maintain portable family correspondence in `config/post_analysis/portable_family_aliases.json` and consensus reference interaction templates in `config/post_analysis/consensus/`. Orthogroup identifiers belong to each inference run. The consensus command derives their correspondence from the current classified library and current candidate report, with candidate evidence assessed per species. Use the optional exact-run inventory only when its membership pertains to the current audit. Keep historical target membership and analysis results in the originating run directory.

Use `--stop-after review` or `--stop-after network` to complete a subset of the stages. Repeat the same command with `--resume` to reuse verified completed stages and continue. The `--assessment-cache PATH` option allows sequential runs to share the persistent, evidence-checked assessment cache. Keep each active analysis in its own output directory.

Preserve the 40/35/25 node component allocation, separate endpoint and pair-feature scores, coverage denominators and evidence states. The integrated publisher retains the supporting evidence and unresolved conditions in the assessment ledger. See the [post-analysis workflow](WORKFLOW.md#molecular-systems-reconstruction-and-evidence-weighting).

## Maintain reference panels and execution environments

The raw input roles and optional named reference panels are configured in `config/input_registry.json`. Use repeated `--reference-file` arguments or `--reference-panel NAME` to select the proteomes and their matching sidecars. Use the [input guide](WORKFLOW.md#prepare-inputs) to prepare target and reference data for new runs.

For environment configuration, use the pinned `config/environment.yml` and `make prepare`. On a managed HPC system, load the required tools and use `make prepare USE_ACTIVE_ENV=1`. Set the analysis thread budget according to the allocated CPUs. The candidate tree workflow accepts a separate IQ-TREE thread count.

## Source layout and release maintenance

Keep editable configurations in `config/`, primary entry points in `main/`, independent maintenance utilities in `maintenance/`, and shared code and reusable libraries in `resource_library/`. Keep local datasets, returned evidence, run outputs and caches at their existing paths.

The [README](../README.md) provides the quick start, [WORKFLOW.md](WORKFLOW.md) describes procedures, and [MANUAL.md](MANUAL.md) explains evidence and outputs. Use relative repository links so the guides work in a local clone and on GitHub.

Refresh the source distribution inventory after intentional source, configuration, library or documentation changes.

~~~bash
python -B maintenance/build_source_manifest.py --write
~~~

The inventory records the deployable source and reusable resources. Existing scientific data and sealed run manifests retain their own recorded checksums. Keep user-specific data and generated analysis outputs local.
