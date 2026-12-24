# Run the integrin-adhesome workflow

Run the examples from `Thesis/integrin_adhesome_analysis` in Bash. The `runs/` and `returned/` paths are examples. Keep each new analysis in its own output directory and use the same path when resuming it.

- [Set up the environment](#set-up-the-environment)
- [Prepare inputs](#prepare-inputs)
- [Run targets](#run-targets)
- [Run calibration and validation](#run-calibration-and-validation)
- [Return external evidence](#return-external-evidence)
- [Find the files for each branch](#find-the-files-for-each-branch)
- [Run individual stages](#run-individual-stages)
- [Generate reports and post hoc reviews](#generate-reports-and-post-hoc-reviews)
- [Benchmark orthogroups](#benchmark-orthogroups)
- [Run optional phylogeny](#run-optional-phylogeny)
- [Recover an interrupted run](#recover-an-interrupted-run)

The [manual](MANUAL.md) explains what the results mean. The [maintenance guide](MAINTENANCE.md) covers diagnostics, dependencies and resource updates.

## Set up the environment

~~~bash
make info
make prepare
conda activate adhesome-workflow-v1
~~~

The [environment specification](../config/environment.yml) lists the tool versions. `make prepare` creates the environment if it is missing and runs a dataset-free readiness check. An existing environment can be updated explicitly with `make env-update`. On managed HPC, load your site's tools and run `make prepare USE_ACTIVE_ENV=1`.

On WSL2, store the active checkout, FASTAs and run directory in the Linux filesystem for faster OrthoFinder I/O. On HPC, use a single node with persistent scratch or project storage. Set `--threads` to the allocated CPUs (for example `"$SLURM_CPUS_PER_TASK"` in a Slurm job). The isolated workflow shares that budget across parallel branches. Use `--schedule serial` to give each branch the budget in turn.

## Prepare inputs

| Input | What to supply |
| --- | --- |
| Targets | Complete **amino-acid** proteome FASTAs, for example in `inputs/target_raw/`. Each target needs a unique code in a JSON file based on [targets.example.json](../config/targets.example.json). An optional `protein_gene_tsv` or `gene_regex` helps identify isoforms. |
| References | Protein FASTAs in your chosen reference directory. Use `--reference-raw` to identify it. When available, include the corresponding `<FASTA-stem>.protein_gene.tsv` sidecar. Use matching assembly provenance. |
| Benchmark | For Open_Orthobench scoring or 12-species core assignment, supply the matching benchmark proteomes under `BENCHMARKS/Input/` and corresponding ground-truth groups under `BENCHMARKS/RefOGs/` inside the reference directory. |
| Controls | The bundled calibration and validation files are under `validation/`. For custom cohorts provide matching FASTA and label tables with the `--calibration-*` or `--validation-*` options. Keep these files separate from production targets. |
| Returned predictions | For each active branch, generate CDD, DeepTMHMM, DeepLoc and SignalP results from that branchâ€™s exported FASTA. [Return these files](#return-external-evidence) after recruitment. |

For a fresh checkout, create the input directories and copy the target example.

~~~bash
mkdir -p inputs/target_raw inputs/reference_raw
cp -n config/targets.example.json config/targets.json
~~~

Edit `config/targets.json` and set `path` to the actual FASTA name relative to `--input-dir`, or use an absolute path. Keep the same codes once you have started the run. The pipeline uses matching gene maps, gene tags or supported suffix conventions before using CD-HIT as a fallback. See the [manual](MANUAL.md#target-references-orthology-and-reference-panel-expansion) for the QC rules.

The commands below use `inputs/target_raw` and `inputs/reference_raw` explicitly. Use the actual paths if your installation stores inputs elsewhere.

## Run targets

~~~bash
python -B main/run_pipeline.py --mode target \
  --input-dir inputs/target_raw --targets-config config/targets.json \
  --reference-raw inputs/reference_raw \
  --out runs/targets --threads 4
~~~

To check your actual input contract before running stages, add `--preflight-only` and choose a separate output such as `runs/targets_preflight`. To validate target headers and mappings without creating a run, use the [staged input check](#run-individual-stages).

The first pass writes `runs/targets/target/handoff/external_candidates.faa`. A calibration self-test also gets its own handoff when its inputs are available. After [external evidence is returned](#return-external-evidence), the target branch prepares the reference panel, runs orthology and benchmarks it when matching ground truth is available. It then writes the audit and post hoc review. For candidate trees, add `--phylogeny` to the target command. Add `--phylogeny-grouping family` for unified family trees.

## Run calibration and validation

~~~bash
python -B main/run_pipeline.py --mode validation \
  --select-labelled-validation --reference-raw inputs/reference_raw \
  --out runs/evaluation --threads 4
~~~

`--select-labelled-validation` uses IDs found in the label table and reports extra FASTA records as excluded. Each branch exports its own `handoff/external_candidates.faa`. After external evidence return, both branches run annotation, audit, post hoc refinement and performance reporting. Whole-panel orthology and phylogeny are target stages.

Where a compatible benchmark panel is available, the validation branch can run the negative-control homologue check before detection. The report identifies the added controls separately. See the [evaluation contract](MANUAL.md#calibration-validation-and-reporting-contracts).

## Return external evidence

Submit the exact `handoff/external_candidates.faa` from each active branch, preserving IDs and amino-acid sequences. Store the following files in a dedicated directory for that branch.

| External tool | Expected filename |
| --- | --- |
| NCBI Batch CD-Search | `NCBI_CDD_adhesome_hitdata.txt` |
| DeepTMHMM | `deeptmhmm_predicted_topologies.3line` |
| DeepLoc | `DeepLoc_adhesome_candidate_list.csv` |
| SignalP | `SignalP_adhesome_candidate_list.txt` |

For the target run above, keep the input and output paths the same and add the returned evidence directories.

~~~bash
python -B main/run_pipeline.py --mode target \
  --input-dir inputs/target_raw --targets-config config/targets.json \
  --reference-raw inputs/reference_raw \
  --out runs/targets --threads 4 --resume \
  --target-context returned/target \
  --calibration-context returned/target_calibration
~~~

For the validation run, use its own branch files.

~~~bash
python -B main/run_pipeline.py --mode validation \
  --select-labelled-validation --reference-raw inputs/reference_raw \
  --out runs/evaluation --threads 4 --resume \
  --calibration-context returned/evaluation_calibration \
  --validation-context returned/validation
~~~

Supply a context flag for each branch that produced a handoff. Omit the calibration context flag when the calibration branch was skipped. `--allow-missing-context` is an explicit alternative that records the missing evidence in the run.

Read `run_summary.json` and each branchâ€™s `branch.log` for progress and status. Exit code 2 means a branch is waiting for external evidence, 1 means a stage failed, and 0 means the requested gates completed. Check `phylogeny_status.json` separately when trees were requested.

## Find the files for each branch

Open the `README.md` in your run directory. It links to each branch's files as they become available. The same relative paths appear under `artifacts` in `run_summary.json`.

| Branch | Run root example | Branch directory |
| --- | --- | --- |
| Target | `runs/targets` | `runs/targets/target/` |
| Calibration paired with target | `runs/targets` | `runs/targets/calibration/` |
| Validation | `runs/evaluation` | `runs/evaluation/validation/` |
| Calibration paired with validation | `runs/evaluation` | `runs/evaluation/calibration/` |

Inside the branch directory, look for these files:

| File | What it is used for |
| --- | --- |
| `handoff/workflow_manifest.json` | Completed recruitment checkpoint for this branch |
| `handoff/external_candidates.faa` | FASTA to submit to the external tools |
| `annotation/workflow_manifest.json` | Completed annotation checkpoint |
| `downstream/recovery.json` | Downstream recovery checkpoint |
| `downstream/final/Stage_2_output.xlsx` | Family audit workbook |
| `downstream/final/workflow_manifest.json` | Sealed audit checkpoint |
| `inputs/sequence_manifest.tsv` | Prepared labelled cohort, for calibration and validation |
| `reports/` | Branch reports, available after the audit |

For an isolated run, use `main/run_pipeline.py --resume` with the original `--out` and matching context flags. For a staged command, supply the actual stage directory, its manifest, or the branch directory. You can also supply the run root with `--branch target`, `--branch validation` or `--branch calibration`.

~~~bash
python -B main/adhesome_workflow.py audit \
  --annotation runs/evaluation --branch validation \
  --out runs/validation_audit_replay

python -B main/adhesome_workflow.py recover \
  --run runs/targets --branch target --threads 4
~~~

Select a branch explicitly at a run root when multiple branches were configured. Use the flat `runs/handoff/` path for a staged run started with `main/adhesome_workflow.py start --out runs/handoff`. Keep calibration files for different runs separate even when the branches use the same reference labels.

## Run individual stages

Use `main/adhesome_workflow.py` to stop after recruitment or annotation, run a preliminary audit, or continue from an existing annotation.

### Check inputs and export candidates

~~~bash
python -B main/adhesome_workflow.py start \
  --input-dir inputs/target_raw --targets-config config/targets.json \
  --out runs/handoff --threads 4 --check-inputs
~~~

Remove `--check-inputs` to recruit candidates. Alternatively, use `--detection PATH` to export from a complete detection batch. Submit `runs/handoff/external_candidates.faa` for external predictions. Supported and provisional hypotheses are available separately as TSVs.

### Import context and audit before orthology

~~~bash
python -B main/adhesome_workflow.py resume \
  --handoff runs/handoff --context-dir returned/target \
  --annotation-only --out runs/annotation --threads 4

python -B main/adhesome_workflow.py audit \
  --annotation runs/annotation --out runs/audit_preliminary
~~~

`resume` uses `Stage_1_output.xlsx` from the handoff for family and module interpretation. Set `--stage1-output PATH` to supply that workbook explicitly. The default `--scope adhesion_associated` scans the adhesion rules and evolutionary variant register. `--scope all` additionally exports context-compatible regulatory sites. Returned files are read in place.

### Add orthology and replay the audit

~~~bash
python -B main/adhesome_workflow.py continue \
  --annotation runs/annotation --reference-raw inputs/reference_raw \
  --out runs/downstream --threads 4
~~~

Omit `--annotation-only` in the earlier `resume` command to run this downstream work automatically under `runs/annotation/downstream/`. The reference panel is generated from your raw references. To expand it, add the FASTAs and sidecars, then run `continue` with a new output directory. Repeat `--reference-file RefA.faa` to select individual files relative to the raw directory, or use a named `--reference-panel` from the [input registry](../config/input_registry.json).

Use a new output directory for an audit replay. The example reuses existing inference and the workflow's isolated-run context coefficient.

~~~bash
python -B main/adhesome_workflow.py audit \
  --annotation runs/annotation --orthology runs/downstream/orthology \
  --benchmark runs/downstream/benchmark \
  --family-coverage expanded --stage2-profile calibrated_v1 \
  --orthogroup-context-weight 1.0 --out runs/audit_with_orthology
~~~

Omit `--benchmark` if there is no matching report. The replay uses existing domain observations. To incorporate changes to the HMM library or the motif context policy, refresh the affected upstream evidence first.

### Find outputs

| Output | Location |
| --- | --- |
| External candidate records | `handoff/external_candidates.faa` and `handoff/hypotheses.tsv` |
| Accepted motifs | `annotation/motifs/adhesion_motif_annotations_by_family/` and its family index |
| Candidate orthology | `downstream/orthology/candidates/` |
| Orthogroup benchmark | `downstream/benchmark/summary.json` and `acceptance_checks.tsv` |
| Audit workbook and table | `downstream/final/Stage_2_output.xlsx` and `audited_family_assignments.tsv` |
| Stage decisions and progress | `recovery.json`, `run_summary.json`, `branch.log` and relevant `logs/command_*.log` |

The panel and OrthoFinder input directories can contain links to prepared FASTAs.
Treat those FASTAs as read-only and keep their source directories available for
recovery. Preparation still writes a new FASTA when the workflow needs to change
IDs, sequences or record order. When the filesystem cannot create a link, the
workflow copies the file to keep the required input path usable.

Locations in isolated runs are relative to the corresponding branch directory. For staged runs, the `--out` path specifies the handoff, annotation, downstream or audit directory directly. Accepted motif loci are stored in per-family tables. The Stage 2 workbook includes motif summaries.

## Generate reports and post hoc reviews

Calibration and validation runs generate their own reports automatically. Look in `calibration/reports/` and `validation/reports/`, including `validation_review.html` and the stagewise performance reports.

To compare saved calibration and validation audit replays, pass both sealed audit directories and the original isolated run. The report uses the frozen reference labels unless you specify equivalent source files.

~~~bash
python -B main/report_audits.py \
  --run runs/evaluation \
  --calibration-audit /path/to/calibration-audit \
  --validation-audit /path/to/validation-audit \
  --out runs/reports_current
~~~

To regenerate one saved target report or the isolated validation review from this bundle:

~~~bash
PYTHONPATH=resource_library python -B -m schisto_adhesome.reports \
  --audit runs/targets/target/downstream/final --out runs/target_report_current

PYTHONPATH=resource_library python -B -m schisto_adhesome.validation_review \
  --run runs/evaluation
~~~

### Post hoc Pfam/CDD review

The isolated workflow runs this review after the audit. You can also review a saved preliminary or orthology-enriched audit in a separate directory.

~~~bash
python -B main/adhesome_workflow.py refine-unresolved \
  --input runs/audit_preliminary/Stage_2_output.xlsx \
  --out runs/refinement_preliminary
~~~

`--check-inputs` checks the input schema and cohort without producing results. For reference-label scoring, use the [refinement reporting guide](../../schisto_pfam_cdd_reclassify/README_local_Pfam_CDD_reclassification.md). Proposals and supported calls flagged for review stay traceable to the original audit.

### Final architecture audit and calibration homologue recovery

~~~bash
python -B main/adhesome_workflow.py architecture-audit \
  --input runs/audit_with_orthology/Stage_2_output.xlsx \
  --out runs/architecture_review
~~~

Use the final audit workbook or its equivalent TSV/CSV. The default uses a frozen reference snapshot and evaluates curated family and divergent architecture rules. The [manual](MANUAL.md#architecture-review) explains the evidence priority and match labels. `--target-domain-hits` accepts a table with `Specie`, `protein_id`, `accession`, `start` and `end`. When supplying CDD hits separately, include reported `hit_type`, `short_name` and available score or completeness fields. Use `--skip-cdd-worksheet` to use those hits in place of the workbook's selected CDD sheet.

For calibration homologue recovery across complete target proteomes, first generate the homology evidence.

~~~bash
python -B maintenance/assess_species_calibrator_recovery.py \
  --target-dir inputs/target_raw --targets-config config/targets.json \
  --calibrators validation/calibration.faa --labels validation/calibration_set.xlsx \
  --audit runs/audit_with_orthology/Stage_2_output.xlsx \
  --out runs/calibrator_recovery --threads 4
~~~

Run `architecture-audit` in a new directory with `--homology-run runs/calibrator_recovery`. Use the same control FASTA and labels in both commands. The two recovery tables report positives and negatives by species and match method, including each Stage 2 grade.

### Molecular systems reconstruction and evidence weighting

Use `post-analysis` after the target audit. It connects the existing post-hoc and architecture reviews, the curated molecular reference registry, functional tiers, mechanistic network projection and the existing family-requirement evaluator. It also accepts a manually reviewed candidate workbook directly. It does not require new orthology or tree inference.

For a new Stage 2 result, supply the exact candidate FASTA and any saved motif context. For example:

~~~bash
python -B main/adhesome_workflow.py post-analysis \
  --audit runs/audit_with_orthology/Stage_2_output.xlsx \
  --fasta runs/targets/target/handoff/external_candidates.faa \
  --evidence-fasta runs/targets/target/handoff/external_candidates.faa \
  --cdd runs/targets/target/annotation/motifs/CDD_hits.tsv \
  --motifs runs/targets/target/annotation/motifs/adhesion_motif_annotations_by_family \
  --topology returned/context/deeptmhmm_predicted_topologies.3line \
  --out runs/molecular_reconstruction --threads 4
~~~

Substitute the actual paths in your run. Only the candidate input, FASTA and output directory are required. The CDD, motif and topology sources are optional; missing or unverified context remains unassessed. Saved CDD, catalytic and evolutionary results require the FASTA used to obtain them. Supply `--refinement` and `--architecture` to reuse completed reviews. Use `--reviewed PATH` in place of `--audit PATH` when a candidate workbook already has reviewed family and architecture decisions and functional tiers. This preserves those manually curated decisions. `--evidence-dir` accepts a saved atlas evidence directory containing `candidates.faa`, `domain_evidence.tsv`, `domain_catalytic_assessment.tsv` and `evolutionary_observations.json`. `--motifs` points to existing indexed motif exports; the pipeline reads them in place.

The [reference registry](../config/post_analysis/reference_registry.json) consolidates the reviewed template IDs, mechanistic alternatives, family tier and role mappings, literature provenance, conditional requirements and evaluated feature definitions. Use `--registry` to select a revised curated registry. `--prior-network` optionally supplies the original node, proposed-edge and edge-feature tables for reuse of exact reviewed candidate/endpoint evidence. If this directory contains the reconciled `final evidence/` release, the workflow uses its verified tables and reviewed provenance. The saved scoring-source contract checks FASTA, CDD, catalytic and evolutionary data, topology, indexed motif files, Pfam accessions and rule configuration before reusing the reconciled scores. Changed evidence triggers current assessment. Reviewed alignment anchors and exact pair observations may be supplied with `--alignment-anchors` and `--pair-evidence`.

`--stop-after review` publishes the reviewed candidate library. `--stop-after network` also constructs the classified candidates and the node/edge libraries. Repeat the same command with `--resume` to complete weighting; verified earlier stages and matching cached candidate requirements are reused. Changed inputs cause affected stages to be rebuilt. The original input files are consumed in place.

| Principal output | Contents |
| --- | --- |
| `reviewed_candidate_library.tsv` | Original audit and reviewed annotations, including unresolved and divergent candidates |
| `classified_candidate_library.tsv` | Functional-tier decisions, rationale and provenance |
| `node_library.csv` | Eligible molecular nodes and scoped computational requirements |
| `proposed_edge_library.csv` | Same-species mechanisms, endpoint roles, requirements and alternatives |
| `weighted_node_library.csv` | Node evidence scored with the 40/35/25 allocation and coverage |
| `weighted_edge_library.csv` | Endpoint support and separate pair-feature compatibility |
| `requirement_assessment_ledger.jsonl` | Stable requirement and observation identifiers, scores, evidence and unresolved conditions |
| `post_analysis_manifest.json`, `assessment_metadata.json` | Input/output hashes, stage status, assessment summaries and validation counts |

See the [manual](MANUAL.md#molecular-reconstruction-and-weighted-evidence) for interpretation. The hidden `.assessment_cache` directory contains reusable assessment and motif indices. The large input libraries are reused, with no combined motif export.

For larger cohorts, use `--stop-after network` to inspect the proposed network before weighting. Set `--max-proposed-edges N` to place an explicit limit on the number of unique proposed edges. The workflow stops if the limit is exceeded, so a truncated network cannot be mistaken for a completed reconstruction. Choose a higher limit and repeat with `--resume` if the complete network is appropriate. Keep each concurrently executing workflow in a separate output directory. Use `--assessment-cache PATH` to reuse a persistent, evidence-checked cache across sequential runs. Completed post-analysis stages are reused by ordered input content hashes and output checksums, allowing the input bundle to be relocated with the same file names and contents.

### Orthogroup consensus network

Post-analysis derives the species panel from the selected current audit. For a subset, repeat `--species "Species name"` on the post-analysis command. The architecture review uses the current orthogroup memberships and portable reviewed architecture profiles by default. For a saved audit with an embedded candidate orthology report, the report is reconciled automatically. Alternatively, supply `--orthology runs/.../orthology` or the current `candidates/candidate_report.tsv`. An ambiguous group assignment remains unassigned; conflicting membership in the audit and report stops reconciliation. The optional `--compartment-family-inventory` is intended only for a reviewed inventory of the same current orthology run.

The independently runnable consensus projection reads a completed post-analysis network checkpoint and the corresponding candidate FASTA:

~~~bash
python -B main/adhesome_workflow.py consensus-network \
  --post-analysis runs/molecular_reconstruction \
  --fasta runs/targets/target/handoff/external_candidates.faa \
  --out runs/orthogroup_consensus
~~~

Repeat `--species` to restrict the projection to one or several species represented in the classified library. Supply `--orthology PATH` to check the current report explicitly. A completed weighting stage supplies the sequence-verified categorical requirement ledger automatically. For additional saved domain, catalytic, evolutionary or topology observations, provide `--evidence-dir PATH` or the explicit `--cdd`, `--catalytic`, `--evolutionary`, `--topology` and corresponding `--evidence-fasta` paths. Earlier network-only checkpoints are also supported, with unavailable features left unassessed. Use `--max-candidate-pairs N` to limit the assessment workload.

The portable [consensus reference library](../config/post_analysis/consensus) separates the source interaction rows, human-symbol family correspondence, reviewed pair templates and endpoint requirements from current target memberships. The projection rebuilds the family-to-orthogroup mapping using independently reviewed candidate identities, preserving mixed families and variants within each orthogroup. Each proposed relationship retains its original reference source and mechanism, orientation, and the compatibility observations for each same-species candidate pair. Family correspondence and the presence of complementary sequence features support computational network hypotheses. Unmapped reference rows and unassigned target groups are counted separately.

| Output | Contents |
| --- | --- |
| `atlas_consensus_orthogroup_nodes.tsv` | Current orthogroup member IDs, species-specific family counts, domain and feature observations |
| `atlas_consensus_reference_edges.tsv` | Family-transferred reference relationships, mechanism-specific compatibility and candidate pairs |
| `consensus_report.json` | Mapping coverage, compatibility counts, excluded/unassigned records and input hashes |

### Calibrator annotation of candidate orthogroups

Target runs write this supplementary assessment under `target/posthoc_orthogroups/` when calibration controls are available. To review an existing set of per-orthogroup **unaligned** FASTAs independently:

~~~bash
python -B maintenance/annotate_orthogroups_calibrators.py \
  --groups-dir /path/to/candidate_orthogroup_fastas \
  --calibrators validation/calibration.faa --labels validation/calibration_set.xlsx \
  --initial-rbh-only --out runs/group_calibrators --threads 4
~~~

Use `--check-inputs` first or `--resume` after interruption. For nonstandard protein IDs, use `--species-map` with `protein_id` and `species` columns. The target recovery denominator is the positive-control count, with matches evaluated among the supplied group members. Use the whole-proteome command above for a different search universe.

When complete BLAST searches already exist, use `--reuse-searches PATH` with the original input files and a new `--out` to regenerate compatible reports. A new alignment search is needed for a more permissive E-value than the original BLAST search.

### Standalone classifier and reconciliation

- [Standalone classifier](../resource_library/adhesome_ml/README.md) covers training, raw FASTA prediction and independent evaluation.
- [Standalone reciprocal BLASTP](../../homology_retrieval/RBH_README.md) searches complete target proteomes with the bundled 235 human calibration positives by default. It reports recovery per species separately from the orthogroup-restricted assessment above.
- [Reconciliation workflow](../../reconciliation/docs/WORKFLOW.md) uses the saved homology run, its curated family mappings and the completed target audit to prepare an independent tree library.

## Benchmark orthogroups

The inference panel must include the proteomes corresponding to the ground-truth group set.

~~~bash
python -B main/adhesome_workflow.py benchmark \
  --orthology runs/downstream/orthology --reference-raw inputs/reference_raw \
  --level root --out runs/benchmark_review
~~~

The default uses the full Open_Orthobench set. For a curated adhesome subset, add `--scope adhesome --selection PATH` using the [RefOG selection template](../resource_library/templates/adhesome_refog_selection.tsv). Prediction groups stay intact when scoring a subset. Use `--level cohort-lca` only when the documented cohort and species-tree mapping support that comparison. Read the [manual](MANUAL.md#benchmark-scope-acceptance-and-weights) for metrics and acceptance.

## Run optional phylogeny

### Candidate trees in the target workflow

Add `--phylogeny` to a target run or to staged `resume`, `continue` or `recover`. The default prepares separate orthogroup trees. Use `--phylogeny-grouping family` to combine groups by supported or provisional audit family. Staged commands accept `--iqtree-threads`, which defaults to up to two threads. Tree-stage status is recorded separately from the audit.

You can also prepare a tree project from sealed evidence and run it by itself.

~~~bash
python -B resource_library/orthology_phylogeny/scripts/phylogeny.py prepare \
  --hogs runs/downstream/orthology/candidates/candidate_HOGs.tsv \
  --orthologues runs/downstream/orthology/candidates/direct_orthologues.tsv \
  --duplications runs/downstream/orthology/candidates/candidate_duplications.tsv \
  --proteomes runs/downstream/panel/proteomes \
  --species-list runs/downstream/panel/species.json \
  --output runs/candidate_trees

python -B resource_library/orthology_phylogeny/scripts/phylogeny.py run \
  --project runs/candidate_trees --threads 4 --iqtree-threads 2
~~~

Use `--allow-missing-duplications` if the source duplication table is unavailable. For family mode, pass `--audit-workbook`, `--target-species` and `--candidate-report` to preparation. Review `groups.tsv` and each `tips.tsv` before running. Add `--resume --retry-failed` to retry failed groups in place, with `--hog GROUP_ID` to limit the selection. See [maintenance](MAINTENANCE.md#troubleshooting-guide) for checkpoint and tool-version checks.

### Review existing trees for identity support

~~~bash
python -B maintenance/prepare_phylogenetic_identity.py \
  --project runs/candidate_trees \
  --reference-labels /path/to/curated_reference_tips.tsv \
  --out runs/tree_identity_review
~~~

The reference table uses exact tree tip IDs with `sequence_id`, `family`, `species` and `source` columns. Without labels, the command produces an inventory or template. When supported-clade evidence is available, opt in to its review with `--phylogenetic-identity-resolution --phylogenetic-identity-evidence runs/tree_identity_review/phylogenetic_identity_evidence.tsv` on `audit`. The isolated wrapper accepts the corresponding branch-specific evidence flag.

### Benchmark-core orthology and species trees

With all 12 benchmark proteomes, the target workflow runs the benchmark core first, records groups present in at least 10/12 core taxa, then assigns the user-selected targets and outgroups. The assignment path uses OrthoFinder 3.1.5 with compatible NumPy. The [manual](MANUAL.md#target-references-orthology-and-reference-panel-expansion) explains panel and QC prerequisites.

Use the separate species-tree driver to infer strict single-copy gene trees and summarize them using ASTRAL and a concatenated alignment.

~~~bash
python -B resource_library/orthology_phylogeny/scripts/species_phylogeny.py prepare \
  --orthology runs/downstream/orthology --panel runs/downstream/panel \
  --out runs/species_trees

python -B resource_library/orthology_phylogeny/scripts/species_phylogeny.py run \
  --project runs/species_trees --threads 4 --iqtree-threads 2
~~~

Install `astral4` or pass `--astral3-jar /path/to/astral.jar` with Java available. The ASTRAL input `gene_trees.tre` uses species labels. The original per-group trees retain protein IDs. The concatenated tree can use configured outgroups present in the alignment. Repeat the `run` command with `--resume` to reuse completed gene trees.

## Recover an interrupted run

| Where it stopped | Command |
| --- | --- |
| Isolated workflow | Repeat the original `main/run_pipeline.py` command with `--resume` and the corresponding context flags. |
| Staged recruitment | Repeat `main/adhesome_workflow.py start` with `--resume` and the same handoff path. |
| Staged annotation | Repeat `resume` with `--retry-failed` when the annotation stopped before publishing motif output. |
| Downstream orthology or audit | Run `main/adhesome_workflow.py recover --run PATH` with the existing directory containing `recovery.json`. |
| Integrated candidate phylogeny | Add `--phylogeny` to `recover`. For a standalone prepared project, use its existing `run --resume --retry-failed` route. |

~~~bash
python -B main/adhesome_workflow.py recover \
  --run runs/downstream --threads 4 --iqtree-threads 2
~~~

Keep the inputs, sealed manifests and tool versions for an existing checkpoint. The [maintenance guide](MAINTENANCE.md) explains legacy adoption and how to distinguish missing tools, annotation problems and failed inference.
