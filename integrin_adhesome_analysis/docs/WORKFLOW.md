# Integrin-adhesome workflow 1.0: operating workflow

Use [MANUAL.md](MANUAL.md) for evidence/resource definitions and
[MAINTENANCE.md](MAINTENANCE.md) for repairs and experiments. Every command below
is for the user to execute locally. Reading this guide does not launch analysis.
Choose new output directories for new scientific configurations and use actual
absolute stored-run paths when reusing the separate installation.

## Clean-state structural validation

```bash
python -B maintenance/validate_deployment.py --dry-run --clean-state --phylogeny \
  --report-dir validation_reports/deployment
```

This plans every conditional workflow without opening target/reference or
calibration/validation datasets. See [deployment maintenance](MAINTENANCE.md#clean-state-deployment-validation)
for input roles, selective references, readiness limits and the changed-file map.
`--preflight-only` remains a real-data preflight; it is not a clean-state dry run.

## 1. Choose the bundle root and prepare the environment

```bash
cd /path/to/Thesis/integrin_adhesome_analysis
make info
make prepare
```

`make prepare` detects WSL, Linux or an HPC scheduler, creates the pinned
`adhesome-workflow-v1` Conda environment only when it is missing, and runs the
clean-state deployment preflight without launching biological analysis. An
existing environment is preserved; `make env-update` is an explicit update.
On a site-managed HPC environment, load the site's modules/environment first
and use `make prepare USE_ACTIVE_ENV=1`; module names are site-specific and are
not guessed by the Makefile. The full dependencies and versions are defined in
`config/environment.yml`. Existing inference checkpoints require their original
environment/tool versions; do not replace OrthoFinder 3.1.5 during recovery.
All commands in this guide run from the bundle root, not from individual
stage/script directories.

### WSL and HPC placement

The pipeline runs under Linux and uses the same Conda environment on WSL2 and
Linux HPC nodes. In WSL, keep the active bundle, large FASTAs and run directory
inside the Linux filesystem (for example `~/work/Thesis/...`), instead of under a mounted drive system 
`/mnt/c` or another Windows-mounted drive. The mounted-drive filesystem can slow
OrthoFinder's many-file workloads substantially; the CLI prints a reminder when
it detects an affected WSL path. The warning does not move files.

On HPC, run inside a **single-node** batch allocation: OrthoFinder and the other
parallel tools use shared-memory threads and do not distribute one run across
multiple nodes. Keep the live run directory on a fast, persistent project/scratch
filesystem. Do not put a resumable run only on
node-local temporary storage. If the scheduler supplies `SLURM_TMPDIR`, Python
temporary files use it when `TMPDIR` is unset. When omitted, `--threads` uses
the scheduler CPU allocation (`SLURM_CPUS_PER_TASK`, `PBS_NP`, `PBS_NUM_PPN`,
`NCPUS`, `NSLOTS` or `LSB_DJOB_NUMPROC`) and otherwise uses up to four CPUs for the isolated wrapper
or eight for the main workflow. `--analysis-threads` defaults to `--threads`;
`--iqtree-threads` defaults to at most two. Explicit values always take priority.
The wrapper's total budget is divided across concurrent calibration/validation
or calibration/target branches. Request a single Slurm task with the CPUs you
intend to use, for example:

```bash
# In a site-specific batch file, set memory and time for your dataset.
#SBATCH --job-name=adhesome
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate adhesome-workflow-v1
cd /path/to/Thesis/integrin_adhesome_analysis
python -u -B main/run_pipeline.py --mode target \
  --input-dir input/target_raw --targets-config config/targets.json \
  --out runs/isolated_targets --threads "$SLURM_CPUS_PER_TASK"
```

Submit that file with the site's scheduler command (for Slurm, `sbatch`). For
PBS, SGE or LSF, use the site's equivalent CPU request and retain the scheduler
allocation variable. Use a new output directory for a new run; use the same
persistent run directory and unchanged software/input contract for recovery.

## 2. Prepare targets and raw references

Create your own `config/targets.json` from `config/targets.example.json` and put the
configured complete protein FASTAs under `input/target_raw/`. Each entry has an
optional `protein_gene_tsv` or `gene_regex`; without either, the preparation
reads gene tags/suffixes from FASTA headers and uses CD-HIT (`-c 0.98 -aS 0.90`)
as the grouping fallback. Sequence QC and longest-representative selection are
deterministic. Target counts and codes are user-defined. Do not select
validation/calibration controls for an isolated production target analysis.

Put ordinary reference FASTAs and, when available, a matching
`<FASTA-stem>.protein_gene.tsv` in
`input/reference_raw/`. Keep original benchmark files under
`input/reference_raw/BENCHMARKS/Input/` and `BENCHMARKS/RefOGs/` as described in
the manual. Add ordinary reference proteomes here before creating a new panel.
The resumed workflow prepares them and writes panel configuration automatically.
The optional targeted human FASTA requires its `.reference.json` scope/hash
sidecar and is not substituted for a complete proteome without declaring scope.

## 3. Recommended isolated validation or target workflow

### Validation and calibration self-test

Start validation and the calibration self-test when its datasets are available:

```bash
python -B main/run_pipeline.py --mode validation \
  --select-labelled-validation --out runs/isolated_validation --threads 4
```

The first run stops at each active branch’s external-evidence handoff. Missing optional calibration inputs skip that self-test with a recorded reason. It selects exactly the
1,737 labelled validation IDs and records the 73 unlabelled FASTA records as
exclusions. Calibration has its separate 581-record population. A total budget
of four threads is shared across the two concurrent branches. Add
`--schedule serial` for serial scheduling, or use `--threads 1`.
`--preflight-only` validates composition/leakage before running stages.

```text
runs/isolated_validation/
  run_contract.json
  preflight.json
  run_summary.json
  calibration_validation_overlap.tsv
  calibration/
    input_manifest.json
    inputs/sequence_manifest.tsv
    handoff/external_candidates.faa
    handoff/hypotheses.tsv
  validation/
    input_manifest.json
    excluded_unlabelled.tsv
    inputs/sequence_manifest.tsv
    handoff/external_candidates.faa
    handoff/hypotheses.tsv
```

Submit each branch's own `external_candidates.faa` to external services, keeping
its exact exported IDs and sequences. Do not submit the original source FASTA
and join returned results by a gene name or human accession.

### Production targets and calibration self-test

```bash
python -B main/run_pipeline.py --mode target \
  --input-dir input/target_raw --targets-config config/targets.json \
  --out runs/isolated_targets --threads 4
```

Target mode runs the independent calibration gate alongside targets; it does
not run independent validation. Control IDs/codes are rejected from production
selection. Completed production-species detection may be reused explicitly with
`--reuse-target-detection /absolute/path/to/handoff/detection` if sequence,
configuration, domain-library and resource hashes still match. This never imports
old mixed control orthogroups; changed inference composition needs new orthology.
Target mode runs the full-panel orthology and benchmark stages. Candidate
phylogeny remains opt-in, consistent with the existing target workflow policy;
request it with `--phylogeny` and optionally set `--phylogeny-grouping family`.
For example, append `--phylogeny --phylogeny-grouping family` to the target
command above. Calibration and validation reject this option and never run the
mainstream whole-panel orthology/phylogeny stages.

## 4. Return external evidence and resume isolated branches

Use separate directories such as `returned/isolated_calibration/` and
`returned/isolated_validation/`, with the existing context contract:

```text
DeepLoc_adhesome_candidate_list.csv
SignalP_adhesome_candidate_list.txt
NCBI_CDD_adhesome_hitdata.txt
deeptmhmm_predicted_topologies.3line
```

Supported filename alternatives remain accepted by the importer. Preserve exact
candidate IDs and full-sequence correspondence before transferring coordinates.

```bash
python -B main/run_pipeline.py --mode validation \
  --select-labelled-validation --out runs/isolated_validation --threads 4 \
  --resume --calibration-context returned/isolated_calibration \
  --validation-context returned/isolated_validation
```

Calibration and validation stop after annotation, family audit and their
performance reports. They do not run OrthoFinder, orthology benchmarking or
phylogeny. The full orthology and benchmark workflow is reserved for target mode.

For target mode repeat its original command with `--resume`,
`--target-context returned/isolated_targets` and the appropriate
`--calibration-context`. Completed resource_library/detection/calibration/orthology checkpoints
are verified and reused. Missing evidence is an external handoff state, not a
reason to silently invent topology. `--allow-missing-context` is an explicit
alternative study policy, not the chosen returned-evidence policy.

If only Python implementation, environment or path-layout files changed after a
run stopped at external-evidence handoff, `--resume` may adopt that update after
verifying the frozen input, settings and references plus both sealed detection
handoffs. Frozen rule/model resources are never adopted this way. The adoption
is recorded in `run_contract_adoptions.json`; changed scientific inputs or settings
still require a new output directory. Calibration and validation do not run
orthology assignment, benchmarking or gene-tree inference. Target runs keep the
complete OrthoFinder results.
Before target core assignment, saved benchmark alignments are checked for
unequal sequence lengths. Malformed alignments are rebuilt from their matching
saved source sequences with FAMSA and the repair hashes are recorded in
`alignment_repairs.tsv`; an unsafe or unrepairable alignment stops before the
expensive assignment step.

Exit status 2 means waiting for external context, 1 means a gate failed, and 0
means the requested gates completed. Check `branch.log`, `branch_status.json`,
`stages.json` and `run_summary.json`. A failed branch does not cancel its peer.
Each branch has its own annotation and final audit. Calibration/validation also
have reference-label performance reports; target runs have full orthology,
benchmark, and optional phylogeny. Target phylogeny remains opt-in. The mode wrapper does
not automatically launch target phylogeny unless requested.

During a run, the terminal shows timestamped `BRANCH` and `STAGE` start,
completion, reuse and failure messages with elapsed time. Each branch's live
output is prefixed `[calibration]`, `[validation]` or `[target]` and is also
saved to that branch's `branch.log`. Long-running commands stream their output;
OrthoFinder's own search and MSA/tree progress counters therefore remain visible
while running. Command-specific stdout/stderr logs and stage receipts remain
available for later diagnosis and resume.

New validation runs/resumes automatically create
`validation/reports/validation_review.html` and `.md` after the audit, and refresh
calibration comparisons once both branches finish. To regenerate only a saved
isolated review:

```bash
python -B -m schisto_adhesome.validation_review --run runs/isolated_validation
```

## 5. Staged workflow for existing or modular runs

### Input preflight and recruitment

```bash
python -B main/adhesome_workflow.py start --targets-config config/targets.json \
  --input-dir input/target_raw --out runs/handoff --threads 4 --check-inputs
```

The preflight does not start analysis or create the handoff. After it passes,
remove `--check-inputs` to run detection. To export from a completed detection
batch, use `--detection /absolute/path/to/detection` instead of `--input-dir`.
An incomplete detection batch cannot be sealed as a complete handoff.

The handoff includes `supported_hypotheses.tsv`, `provisional_hypotheses.tsv`,
`hypotheses.tsv`, `external_candidates.faa`, component hypotheses, reference
coverage and provenance. Alternatives for the same protein are retained,
including fibronectin-like candidates. External evidence comes back against
these exported sequence IDs.

### Resume through annotation and downstream stages

```bash
python -B main/adhesome_workflow.py resume --handoff runs/handoff \
  --context-dir returned/context --reference-raw input/reference_raw \
  --out runs/annotation --threads 4
```

This performs context/motif annotation, automatic reference preparation/panel
configuration, orthology, benchmarking and the final audit. It does not pause
for hand-written reference JSON. `--annotation-only` deliberately stops after
annotation. `--topology-file returned/predicted_topologies.3line` is available
for a topology-only return. `--motif-scope master` explicitly selects the full
347-rule library instead of the adhesion subset.

The terminal reports each checkpointed stage with a UTC timestamp, elapsed
time, and `START`, `COMPLETE`, `REUSE` or `FAILED` status. Tool output is streamed
to the terminal and copied to `logs/command_NNN.log`; OrthoFinder's native
progress counters and time estimates are visible during inference rather than
appearing only after the command ends. The same progress messages are retained
in the parent run/branch log.

If annotation is already complete, use its actual sealed directory:

```bash
python -B main/adhesome_workflow.py continue --annotation runs/annotation \
  --reference-raw input/reference_raw --out runs/downstream_new --threads 4
```

`continue` creates a new downstream analysis. It is useful after reference
expansion; it is not the command to resume a partially inferred old partition.
For a failed existing downstream checkpoint use recovery as below.

```text
runs/annotation/downstream/
  references/panel.auto.json
  panel/
  orthology/
  benchmark/summary.json
  final/Stage_2_output.xlsx
  final/joined_evidence.tsv
  recovery.json
  workflow_manifest.json
```

### Expand a reference panel

Add appropriate FASTAs/GFF/TSV sidecars to the raw-reference directory, then use
a new `continue` output. The `calibrate` and `orthology` subcommands also expose
modular panel/inference controls; inspect their `--help` before choosing an
explicit manual route. `--compare /absolute/path/to/previous/orthology` records
panel comparisons where supported. Existing panels/results remain fixed.
The hand-written panel format in `config/panel.example.json` is an optional
advanced route, not a required step in the automatic workflow.

## 6. Audit replay without repeating searches or inference

Use current `calibrated_v1` and the canonical paired rules with already completed,
matching annotation and orthology:

```bash
python -B main/adhesome_workflow.py audit \
  --annotation /absolute/path/to/stored/annotation \
  --orthology /absolute/path/to/stored/orthology \
  --benchmark /absolute/path/to/stored/benchmark \
  --out runs/audit_current \
  --family-coverage expanded --stage2-profile calibrated_v1 \
  --orthogroup-context-weight 1.0
```

Omit `--benchmark` if no compatible report is available. The fixed coefficient
preserves the isolated routine baseline; omit the fixed override only for an
explicit comparison with the core's benchmark-dependent policy. The command
does not rerun detection, annotation, OrthoFinder or phylogeny. New HMM models
cannot appear in cached domain observations merely through an audit replay.
The annotation folder must contain its actual `workflow_manifest.json`; a
documentation example such as `runs/resumed` is not created by recovery.

### Calibration and validation reports from standalone audits

Both audit folders must be completed/sealed. Use the original isolated run and
its reference labels. For the saved installation:

```bash
INSTALL=/path/to/pipeline_validation/integrin_adhesome_analysis

python -B main/report_audits.py \
  --run "$INSTALL/runs/isolated_validation" \
  --calibration-audit runs/audits_current/calibration \
  --validation-audit runs/audits_current/validation \
  --calibration-labels "$INSTALL/02_calibration_set/calibration_set.xlsx" \
  --validation-labels "$INSTALL/02_calibration_set/validation_set.csv" \
  --out runs/reports_current
```

Replace the audit paths with the actual outputs. Labels default to the frozen
run contract if their flags are omitted. A repackaged calibration workbook may
be allowed **only** with `--allow-equivalent-calibration-label-bytes`, which
still requires every evaluation field, ID, sequence and cohort selection to
match the frozen manifest. It never relaxes validation-label hash checks.

The separate output provides `report.html`,
`calibration/calibration_review.html`, `validation/validation_review.html`,
metrics, family metrics, errors, predictions and reporting provenance. It does
not refit rules/calibration or rewrite either audit/original dashboard.

For real targets, report the completed target audit separately:

```bash
python -B -m schisto_adhesome.reports --audit runs/audits_current/target \
  --out runs/target_report_current --exclude-species validation
```

The exclusion is an exact stored species code and affects reporting only. It
handles historical mixed-target runs without modifying their sealed audits.

## 7. Benchmark existing inference or select a subset

The inference panel must already contain the matching original benchmark
proteomes. Adding them afterward needs new inference.

```bash
python -B main/adhesome_workflow.py benchmark \
  --orthology /absolute/path/to/stored/orthology \
  --reference-raw input/reference_raw --level root --out runs/benchmark_review
```

Explicit alternatives:

```text
--level cohort-lca
--scope adhesome --selection input/reference_raw/adhesome_refog_selection.tsv
--protocol custom
--quality-policy /absolute/path/to/quality_policy.json
```

Select only options appropriate to your declared evaluation. The workflow forms
are `--benchmark-level`, `--benchmark-scope`, `--benchmark-selection`,
`--benchmark-protocol`, `--benchmark-quality-policy`. Subset curation uses the
header-only template in `resource_library/templates/adhesome_refog_selection.tsv`. Keep full
predicted groups and preserve root/cohort-level distinctions. A failed full
benchmark does not trigger subset fallback. Use the resulting sealed report
explicitly in a new audit. Benchmark input status and precision/F1 acceptance
remain separate in `summary.json` and `acceptance_checks.tsv`.

## 8. Optional integrated phylogeny and identity review

Add `--phylogeny` to staged resume/continue to request inference **after** audit.
For family trees also add `--phylogeny-grouping family`. Grouping alone does not
launch trees. Missing maintenance, bad alignments or tree failures preserve the audit.
Integrated IQ-TREE threads default independently to two; use
`--iqtree-threads 2` explicitly when reproducing that choice.

To prepare audited A/B/C family trees from existing evidence without repeating
orthology:

```bash
python -B resource_library/orthology_phylogeny/scripts/phylogeny.py prepare \
  --hogs /absolute/path/to/orthology/candidates/candidate_HOGs.tsv \
  --orthologues /absolute/path/to/orthology/candidates/direct_orthologues.tsv \
  --duplications /absolute/path/to/orthology/candidates/candidate_duplications.tsv \
  --proteomes /absolute/path/to/panel/proteomes \
  --species-list /absolute/path/to/panel/species.json \
  --target-species /absolute/path/to/panel/targets.json \
  --audit-workbook runs/audit_current/Stage_2_output.xlsx \
  --candidate-report /absolute/path/to/orthology/candidates/candidate_report.tsv \
  --output runs/family_phylogeny
```

If duplication evidence is genuinely unavailable, explicitly use
`--allow-missing-duplications` instead of its path. Repeat `--family` for selected
audit family names. Inspect `groups.tsv`, `family_candidate_coverage.tsv`,
`family_orthogroups.tsv`, per-family `tips.tsv` and the preparation manifest
before inference. Target members without source orthogroups remain traceable.

```bash
python -B resource_library/orthology_phylogeny/scripts/phylogeny.py run \
  --project runs/family_phylogeny --threads 2 --iqtree-threads 2
```

For interruption recovery repeat with `--resume`. To retry reviewed failed
groups in place, add `--resume --retry-failed`; `--hog GROUP_ID` limits a group.
Do not confuse this integrated CLI or its filenames with the sibling standalone
family-phylogeny runner described in that bundle's own docs.

### Target benchmark-core orthology and species-tree inference

Target mode only: when the automatic reference panel includes the 12 RefOG-linked proteomes in
`input/reference_raw/BENCHMARKS/Input`, the orthology stage runs OrthoFinder on
those 12 core species first, records core groups present in at least 10/12 taxa,
then assigns every user-selected target and reference proteome with OrthoFinder
`--assign --core`. Target and outgroup counts are set by the user's target
configuration and selected raw reference files; they are not fixed at seven and
four. The final assigned result retains the full
predicted orthogroup set for benchmark scoring; `inference/core_consensus.tsv`
is a separate occupancy-qualified list. This requires OrthoFinder support for
`--assign` and `--core`, and MSA-based OrthoFinder mode. Validation and calibration
do not enter this stage or run any orthology assessment.

The shared proteome preparation and QC runs before detection/orthology. A
`protein_gene.tsv` is optional; when selected in target configuration or found
beside a raw reference as `<FASTA-stem>.protein_gene.tsv`, it must have
`protein_id` and `gene_id` columns and drives longest-isoform grouping. Without
that map, preparation checks configured/header `gene:ID` or `gene=ID` fields,
then conservative repeated dot/suffix patterns, and uses CD-HIT only for
remaining ungrouped proteins (`-c 0.98 -aS 0.90`). It writes the selected
representatives and complete `identifier_map.tsv`/`sequence_qc.tsv` provenance.
QC uses the current thresholds: minimum length 30, ambiguous fraction at most
0.05, and maximum continuous ambiguous run 20; invalid-residue, stop-marker,
duplicate-ID, and clustering decisions are recorded.
For the assembly-composition review, add `<FASTA-stem>.reference.json` with
`fasta_sha256`, `assembly_level`, and `completeness_percent` fields. These
metadata are reported per core species; missing values remain unverified.

The selected current 12-species set is used as the benchmark core as requested.
The assembly review records which entries have chromosome/scaffold level and
completeness metadata; missing metadata remains unverified. Additional targets
and reference/outgroup species can be selected without editing the orthology
algorithm or meeting a fixed total of 23 proteomes.

After orthology, prepare strict single-copy consensus gene trees and run the
optional coalescent and concatenated analyses:

```bash
python -B resource_library/orthology_phylogeny/scripts/species_phylogeny.py prepare \
  --orthology runs/annotation/downstream/orthology \
  --panel runs/annotation/downstream/panel \
  --out runs/annotation/species_phylogeny

python -B resource_library/orthology_phylogeny/scripts/species_phylogeny.py run \
  --project runs/annotation/species_phylogeny --threads 4 --iqtree-threads 2
```

The default tree set requires presence in at least 10/12 benchmark taxa and
up to five target taxa (or all configured targets if fewer), with a dynamically
bounded minimum total occupancy and at most one sequence per included species.
Outgroups are included in each gene tree when present as
single-copy members. Gene trees use MAFFT L-INS-i, trimAl `-gappyout`, and
IQ-TREE maximum likelihood with model selection and 1,000 ultrafast bootstrap
replicates. The script also infers a concatenated IQ-TREE species tree and
summarizes gene trees with ASTRAL-IV by default. Install `astral4` first, or
supply an ASTRAL-III jar using `--astral3-jar <path>` on the `run` command.
The ASTRAL tree is written unrooted with available outgroup tips retained; the
concatenated IQ-TREE analysis uses the configured outgroups for rooting. This
project is separate from optional family-level adhesome trees. Resume with
`run --resume`; completed gene trees are reused.

Existing-tree identity review is a separate optional operation:

```bash
python -B maintenance/prepare_phylogenetic_identity.py \
  --project /absolute/path/to/stored/phylogeny \
  --reference-labels /absolute/path/to/curated_reference_tip_labels.tsv \
  --out runs/identity_tree_review
```

Without reference labels this creates an inventory/template, not inferred
identities. Labels require `sequence_id`, `family`, `species`, `source` and exact
tip IDs. Add both `--phylogenetic-identity-resolution` and
`--phylogenetic-identity-evidence runs/identity_tree_review/phylogenetic_identity_evidence.tsv`
to an audit only when the evidence is supplied. Isolated workflows use the
corresponding branch-specific calibration/validation/target evidence flags.
See the manual for identity scope and rooting/reconciliation requirements.

## 9. Resume an existing failed run

For unfinished resource_library/detection/handoff, `start --resume` verifies and preserves
completed target evidence. A known invalid transcript target can be explicitly
excluded with `--exclude-target Sguin`; do not silently omit successful targets.
This is different from the `resume --handoff` external-return command.

```bash
python -B main/adhesome_workflow.py start --resume --exclude-target Sguin \
  --input-dir input/target_raw --targets-config config/targets.json \
  --out runs/handoff --threads 4
```

For a saved automatic downstream recovery checkpoint:

```bash
python -B main/adhesome_workflow.py recover \
  --run /absolute/path/to/existing/downstream --threads 2 --iqtree-threads 2
```

Use only actual saved paths and avoid a second writer to the same run.
`--adopt-existing --annotation ACTUAL_ANNOTATION_PATH` is an explicit legacy
adoption route requiring verified panel/reference provenance. Adding
`--phylogeny`, `--retry-benchmark`, or changing dependent-stage inputs can replace
stage outputs and invoke archival behavior in the legacy core. These are not
blanket no-backup operations. For no-archive benchmark/audit refresh, use new
standalone output directories instead. The isolated wrapper refuses legacy
recovery paths that would silently archive partial evidence.

See [MAINTENANCE.md](MAINTENANCE.md) for input/reference repairs, saved-version
constraints, probability refits and resource checks. No guide command changes
the scientific policies merely by being documented here.

## Optional independent RBH / main-audit reconciliation

The [reconciliation guide](../../reconciliation/docs/WORKFLOW.md) documents a
separate candidate handoff and `library_reconciled` family-tree library. The
three scientific workflows remain independently runnable. Existing audit
classifications, family libraries and analysis checkpoints are unchanged. Use
the new `rbh_audit_reconciled_v1` run name for this library; its source annotations
and short tree identifiers are traceable in the accompanying TSV files.

## Optional post hoc refinement of unresolved Stage 2 assignments

Post hoc refinement needs a saved Stage 2 workbook, but it does not require
orthology. You can create a preliminary Stage 2 audit immediately after motif
annotation, review its Pfam/CDD evidence, and later repeat the refinement against
the orthology-enriched audit. Keep each pass in a separate output directory.

First produce motif annotation without automatically entering the downstream
reference/orthology workflow:

```bash
python -B main/adhesome_workflow.py resume \
  --handoff runs/handoff/validation \
  --context-dir returned/validation \
  --out runs/annotation/validation \
  --annotation-only
```

Run a preliminary audit from annotation alone. Omitting `--orthology` marks
orthology and benchmark fields as not run; the family audit uses the available
Stage 1, external-context, Pfam/CDD and motif evidence:

```bash
python -B main/adhesome_workflow.py audit \
  --annotation runs/annotation/validation \
  --out runs/preliminary_audit/validation
```

The same command works on a production-target annotation. Validation branches
also generate the control performance evaluation when the validation target is
present. This preliminary audit is a separate snapshot; it does not occupy or
modify the later `annotation/downstream/final` result.

Run the independent post hoc refinement and report before orthology:

```bash
python -B main/adhesome_workflow.py refine-unresolved \
  --input runs/preliminary_audit/validation/Stage_2_output.xlsx \
  --out runs/posthoc_domain_review_v1/validation

python -B main/adhesome_workflow.py report-refinement \
  --refinement runs/posthoc_domain_review_v1/validation \
  --labels validation/validation_set.csv \
  --sequence-manifest runs/annotation/validation/inputs/sequence_manifest.tsv \
  --kind validation \
  --out runs/posthoc_performance_v1/validation
```

`--check-inputs` validates the input without writing outputs; `--out` is optional
in that mode. The audit TSV/CSV export is also accepted. Use a new output folder
outside the sealed source audit. This invokes the sibling
[`schisto_pfam_cdd_reclassify`](../../schisto_pfam_cdd_reclassify/README_local_Pfam_CDD_reclassification.md)
adapter and does not restart detection, orthology, audit, calibration or phylogeny.
The refinement can be run again later against the second audit; choose a new
`--out` directory for each pass.

The separate `Stage_2_posthoc_refinement.tsv` preserves every source column and
adds `posthoc_*` proposal fields. Supported and negative-excluded assignments are
preserved; unresolved, ambiguous and provisional assignments enter review.
`Schisto_unassigned_Pfam_CDD_classification.tsv` contains only that review subset.
Review tiers A–D are heuristic domain evidence tiers, distinct from audit grades
and calibrated probabilities. They do not change validation performance metrics
or promote original assignments automatically. The source workbook is unchanged.

The integrated branch workflow now runs this refinement automatically after the
Stage 3 family audit for target, calibration and validation branches. It writes a
separate `posthoc_refinement/` directory and never edits the original Stage 2
workbook or audit TSV. Calibration and validation branches also write
`reports/posthoc_performance/` and `reports/stage_performance/`. The latter has
`stage_performance.tsv` (binary and family precision/recall/F1 at each step),
`stage_changes.tsv` (incremental FP/FN, precision, recall and F1 changes),
`candidate_changes.tsv` (post hoc proposal evidence and supported assignments
flagged for review), `summary.json` and an HTML report. A/B proposals appear as a
separate proposal-only view and as an explicitly counterfactual cumulative view;
they are not silently accepted into the audit.

The stagewise comparison uses the exact same labelled cohort and denominator at
every point. Stage 1 is candidate recruitment. Stage 2 is the saved pre-exclusion
family annotation. Stage 3 is the final supported A/B audit after configured
negative-exclusion gates. The post hoc row evaluates A/B proposals on their own;
the cumulative post hoc row retains Stage 3 calls and adds A/B proposals. Family
metrics omit positive controls without expected-family labels, while binary
candidate metrics retain them. Calibration and validation reports are generated
separately from their own labels and predictions.

Before validation detection starts, the workflow looks under the configured raw
reference directory for a unique `Benchmark/Input` or `Benchmarks/Input` folder.
When present, it runs the existing `homology_retrieval` against that panel using
the human-derived validation negative controls. Only exact source-sequence
mapping plus reciprocal-best-hit records with a unique query/target pair and a
unique target sequence in that proteome are added. Sequences already present in
the labelled control panel are not duplicated. Augmentations are kept in the
validation run only, with source control IDs and RBH evidence in
`validation/negative_homology/`; uncertain or augmented-reference-only matches
are excluded. If no benchmark folder is available, validation continues with the
original negative panel and records the homology step as unavailable. The report
labels these additions as benchmark-derived negative controls, not as independent
ground-truth labels for protein-family identity.

To evaluate saved calibration or validation refinement outputs against their
reference labels, without repeating classification:

```bash
python -B main/adhesome_workflow.py report-refinement \
  --refinement /absolute/path/to/completed/posthoc/validation \
  --labels /absolute/path/to/validation_set.csv \
  --sequence-manifest /absolute/path/to/validation/inputs/sequence_manifest.tsv \
  --kind validation \
  --out runs/posthoc_performance_v1/validation
```

For calibration select `--kind calibration`, `calibration_set.xlsx` and the
calibration branch's own sequence manifest. Original supported calls, tier A
proposals and tier A+B proposals receive separate performance tables and confusion
counts. Full-cohort metrics retain missing audit positives as false negatives;
proposal-only metrics also report the eligible unresolved subset. Family-label
coverage gaps are explicit. No combined/promoted audit result is generated.

After orthology completes, refine the new enriched audit and rerun the report in
a new directory. Supply `--orthogroups` with that branch's saved `Orthogroups.tsv` and
`--panel-proteomes` with its `downstream/panel/proteomes` directory to add
positive-control reconstruction counts by species and match type. These inputs
must belong to the same saved branch. Recovery requires a full-length identical
sequence in the control's orthogroup from the same-species reference proteome.
ID agreement does not affect recovery. Available identical sequences missing
from the group and other same-species members are reported separately. Species
without a mapped reference are not assessable. See the sibling guide for
mapping overrides.

To run orthology and the orthology-enriched audit after the preliminary pass,
continue from the same annotation in a new downstream directory:

```bash
python -B main/adhesome_workflow.py continue \
  --annotation runs/annotation/validation \
  --out runs/annotation/validation/downstream \
  --threads 4 --analysis-threads 4
```

`continue` prepares references, runs orthology and the benchmark, then writes
the enriched audit at `runs/annotation/validation/downstream/final/Stage_2_output.xlsx`.
If a downstream stage fails, resume it with
`python -B main/adhesome_workflow.py recover --run runs/annotation/validation/downstream`.
Once the enriched audit and reports are
ready, run `recover --run runs/annotation/validation/downstream --phylogeny` to
start or resume the optional phylogeny without repeating completed orthology or
audit stages.

## Standalone machine-learning family classifier

This classifier is an independent tool. The main workflow does not invoke its
random-forest model or use it to replace Stage 2, the audit, or orthology. Use the
commands in this section only when you explicitly want a separate classifier
analysis and its outputs.

### Raw FASTA without Stage 1

`predict --fasta` accepts unknown sequences directly when `--evidence-dir` is
omitted. Every sequence is scanned, with no Stage 1 recruitment filter.
Package the existing calibration evidence and matching model resources once:

```bash
python -B resource_library/adhesome_ml/classifier.py prepare-raw \
  --model runs/ml_family_v6_3/model \
  --calibration runs/isolated_validation/calibration \
  --out resource_library/adhesome_ml/contextual_evidence
```

Preparation copies and verifies existing resources without searches or fitting.
The local ML directory holds raw calibration evidence (including no-hit records),
motif definitions, model feature names, matching Pfam HMM splits, forward/reverse
reference FASTAs, and the model's frozen calibration-only CDD bank. The manifest
records checksums, feature builders and provenance. Validation data, audit decisions
and Stage 1 family assignments are excluded. Existing packages are never overwritten;
choose a new directory after changing the model, feature code or resources.
Generated packages are local resources excluded from Git.

```bash
python -B resource_library/adhesome_ml/classifier.py predict \
  --model runs/ml_family_v6_3/model \
  --fasta /path/to/unknown_proteins.faa \
  --raw-features resource_library/adhesome_ml/contextual_evidence \
  --out runs/raw_sequence_prediction/predictions.tsv --threads 4
```

HMMER (`hmmpress`, `hmmscan`), BLAST+ (`blastp`) and the existing ML Python
dependencies are required. Up to 250 proteins are accepted per invocation; add
`--batch` for larger inputs in sequential batches of at most 250. Each batch
measures Pfam, motif, directional homology and CDD evidence, then uses the existing
models and evidence gates. No-hit queries remain in predictions. Calibration
annotations are not transferred by exact sequence lookup; reference topology and
localization are not copied to unknown proteins. Temporary search files are cleaned
after use; predictions retain the feature-source and library-checksum provenance.
Progress is printed live. BLAST E-values can vary with batch search space, as in
the existing scans. Existing validation results do not establish raw-FASTA recall;
evaluate this route on withheld sequences before claiming improvements. The main
adhesome workflow remains independent of the standalone classifier.

The v5.8 classifier learns adhesome membership and named protein families from the
calibration branch. It verifies prepared FASTAs against saved Pfam scans and labelled
sequence manifests, rescans every sequence against the motif library, and searches
protein sequences against a frozen calibration-only CDD domain-fragment bank using
BLASTP. The bank preserves specific, non-specific and broad/superfamily evidence
separately, with source family and CDD accession labels. Features include aligned
similarity, identity, query/subject coverage, per-class and per-family support,
accession hits, domain order and copy number. Pfam, motif, architecture and directional
homology features remain active. Stage 2 identity-rule features are derived from measurable sequence evidence only: required model groups and counts, configured CDD-name patterns, ordered groups, maximum/repeat domain constraints, and sequence length ranges. The current rule JSON defines no separate motif/residue schema, so no motif features are inferred from unrelated fields. Topology, orthology/orthogroups, localization and signal peptide are excluded from this new feature block. Stage 1 family hypotheses and audit calls are context
only; they do not constrain the family ranking.

The family feature layer also parses sequence conditions from the independent post-hoc
Pfam/CDD refinement rules. It adds boolean rule-condition signals and individual
Pfam/CDD signature presence and copy counts, including partial signatures that do
not satisfy a complete post-hoc rule. Concurrent signals are represented as
sequence evidence; the model does not import post-hoc proposed family names,
tiers, rescue flags, assignment tables, orthogroup arguments or final audit calls.
These features are computed the same way for calibration, validation and target
prediction. The inspected post-hoc rules currently express Pfam/CDD conditions,
not motif predicates or domain-order constraints; the classifier's existing
sequence-motif and Stage 2 domain-order features remain active. Validation labels
are never used for fitting.

The frozen CDD reference bank retains all 20,003 SHA-256-verified fragments from the
41,798 calibration hit records across 5,570 CDD accessions, including fragments whose
source positive controls lack a trusted family label. Such fragments contribute only
their available CDD class/accession/annotation evidence; no family label is invented.
Validation-origin fragments are excluded. Query and subject coverage use inclusive
BLAST HSP coordinate spans divided by full sequence lengths, capped at 1.0. Calibration
query features exclude reference fragments sourced from the same protein. Validation
sequences are searched against the calibration bank, and validation-origin CDD
fragments never enter training. The frozen bank is saved with the model and is used
for every target candidate in batches of at most 250. Exact sequence equality is used
only for input integrity and overlap reporting, never as a prediction feature.

Unambiguous expected-family labels train the family model. Multi-label controls are
collapsed only when a configured common parent exists; other unmapped controls remain
in membership evaluation. Every target is ranked against learned families regardless
of Stage 1 hypotheses. Membership still uses its calibrated probability. Named-family
calls now use the previous raw-vote decision policy, subject to the same minimum-example,
vote-margin and sequence-evidence gates, and are restricted to the configured core and
expanded-regulatory adhesome families in `config/ml_classifier/classifier.json`. The
allowlist includes integrin alpha/beta, talin, kindlin, PINCH, parvin, paxillin, alpha
actinin, ENA/VASP, conventional actin, zyxin/ajuba, filamin, tensin, ILK, vinculin,
FAK/PTK2, Src, Rho GTPase/RhoGEF, PAK, PIP5K, PI3K, PTEN, FARP, cytohesin, ARF/ARF-GAP,
calpain, dynamin and Abl. Unlisted family calls abstain to domain-only or unresolved.
The configured broad groups can emit LIM-scaffold, paxillin-family, SH3/SH2 tyrosine-kinase,
generic PTP-screen, and RhoGEF calls; these labels intentionally stop short of a child-family
claim. For configured shared-core groups, the common domain architecture alone cannot make
a specific call: the CDD identity-rule signature or CDD-fragment match must uniquely support
one member. Missing, shared, or conflicting CDD evidence collapses a sufficiently supported
group vote to its configured broad label. The configured collisions cover the three-LIM
PINCH/zyxin/ajuba core, the ordered SH3/SH2/kinase Src/Abl core, the shared tensin/PTEN
PF10409 core, and the paxillin subfamily core. Provisional family-identity-rule proposals
follow the same scope. CDD hit class alone does not establish family identity.
The membership model retains its sigmoid calibration from group-disjoint out-of-fold
calibration predictions. CD-HIT groups sequences at 98% identity with at least 90%
coverage of both sequences for fold assignment; if CD-HIT is unavailable or fails,
exact-sequence SHA-256 groups are used and the fallback is recorded. Group identifiers
control folds only and never enter prediction features. Membership probabilities remain
conditional on the labelled control distribution. Named-family assignments use raw
Random Forest vote fractions and margins as decision scores, not probabilities; there is
no calibrated-family call path or calibrated-family comparison in prediction/report
outputs.

The default top-family raw-vote fraction is `0.30` and the default minimum margin is
`0.30`. The same vote-fraction cutoff applies to aggregate broad-family support; the
margin gate applies to specific-family calls, leaving supported broad calls available
when child families are ambiguous. Both values can be overridden when evaluating or
predicting, including from the full sensitivity grid. The validation report evaluates the
configured grid (0.25–0.65 vote fraction and 0.00–0.30 margin) with membership, family
evidence, broad-family hierarchy and whitelist gates held fixed. It reports
the lowest tested margin at which a pair strictly improves both family-compatible
precision and recall over the active default/override; ties use F1, recall, precision,
then the lower vote-fraction cutoff. This result is exploratory and never changes the
configured defaults automatically. The membership calibrator is fit on calibration data
only; validation labels are evaluation inputs to the sensitivity report, not model-fit
inputs. A threshold chosen from that report needs confirmation on an independent cohort.

Training and standalone validation evaluation write
`raw_vote_family_threshold_sensitivity.tsv` with the full labelled-control grid. Every
target prediction also writes a `*.raw_vote_family_threshold_sensitivity.tsv` sidecar with
the call count and family distribution for each tested pair. The prediction TSV contains
per-protein alternative family calls for the same grid. Without reference labels, these
target outputs describe assignment changes only and do not report precision or recall.

Train and independently evaluate using a new model directory:

```bash
python -B resource_library/adhesome_ml/classifier.py train \
  --calibration runs/isolated_validation/calibration \
  --validation runs/isolated_validation/validation \
  --out runs/ml_family_v5_8/model --jobs 4
```

To report the incremental change against the prior model, include its saved
validation predictions. The TSV must contain the same unique validation IDs; it is
comparison-only and is never used to train the classifier:

```bash
python -B resource_library/adhesome_ml/classifier.py train \
  --calibration runs/isolated_validation/calibration \
  --validation runs/isolated_validation/validation \
  --baseline-validation-predictions runs/ml_family_v5_2/model/validation_predictions.tsv \
  --out runs/ml_family_v5_8_comparison/model --jobs 4
```

The JSON and HTML reports compare membership sensitivity/recall, false negatives,
precision, false positives, F1, correctly recovered positives, exact-family accuracy,
and specific- and broad-family accuracy on a fixed cohort and denominator. Family
calling is reported from raw-vote thresholds and evidence gates only.

The model directory contains the frozen CDD FASTA and metadata, model, training labels,
validation predictions and HTML/JSON metrics. Reports include membership and family
performance, abstentions, unseen labels, calibration overlap, membership probability
reliability, raw-vote threshold sensitivity, and the membership fold receipt in
`probability_calibration_folds.tsv`. Sequence non-overlap does not establish evolutionary
independence. The v5.8 workflow requires BLASTP in PATH in addition to the existing
workflow dependencies.

Classifier policy 5.5 adds a separate family-identity-rule review path without
changing the v5.4 Random Forest model or its acceptance gates. A provisional rule
candidate is emitted only when all required sequence-domain groups and a non-placeholder
specific CDD signature match, along with any configured order, copy or length
constraints. The TSV preserves the Random Forest call and adds `rule_family_candidate`,
`rule_candidate_status`, `rule_candidate_evidence_json`, and conflict/untrained-family
flags. Rule candidates are provisional evidence, not Random Forest predictions or
accepted audit assignments. Validation reports score this path separately and do not
use validation labels to tune it. No family-specific HMM profiles or new training
labels are fabricated; they require independently curated reference sequences.

Classifier policy 5.6 makes the evidence-gated family-resolution step similarity-aware.
The CDD search is expanded through E-value `1e-2`; the existing `cdd:*` feature values
used by the membership model remain restricted to their prior `1e-3` search ceiling.
The binary membership model excludes the new `family_similarity:*` features, so its
membership decision and cutoff are unchanged. Family resolution may now use a
calibration-bank CDD-fragment match that passes both an E-value and query/subject
coverage threshold, alongside the raw-vote family ranking, margins, domain architecture,
and Stage 2 identity-rule support. It never compares exact sequence strings.

The default family-resolution profile is `balanced`; target prediction can select
`strict`, `balanced`, or `sensitive`; if omitted, prediction uses the profile frozen
in the model. These profiles change only the family-assignment support thresholds.
To allow a particular family rule to accept a more divergent CDD match, a rule in
`config/annotation/family_identity_rules.json` may optionally include
`sequence_similarity_policy` with `specific` and/or `broad` objects containing
`max_evalue`, `min_query_coverage`, and `min_subject_coverage`. A family-specific
threshold adds another permitted evidence route while retaining the selected global
profile. Its E-value cannot exceed `search_max_evalue` (`1e-2`). For example:

```json
{
  "id": "example_family_rule",
  "family": "Example family",
  "sequence_similarity_policy": {
    "specific": {
      "max_evalue": 0.0001,
      "min_query_coverage": 0.03,
      "min_subject_coverage": 0.2
    }
  }
}
```

This adjusts family-resolution support only. The family vote, margin, and minimum
training examples remain required; the adhesome-membership model, cutoff, and output
are unchanged. Prediction TSVs record the matched reference fragment, CDD annotation
and accession, identity, bit score, coverage, and whether the selected profile or a
family identity rule supplied the passing threshold. Changes to family identity rules
remain subject to the model's frozen rule-hash check.

For the standalone classifier, pass the profile explicitly when predicting:

```bash
python -B resource_library/adhesome_ml/classifier.py predict \
  --model runs/ml_family_v5_8/model \
  --fasta runs/target/handoff/external_candidates.faa \
  --evidence-dir runs/target/handoff/detection \
  --family-similarity-profile sensitive --batch \
  --out runs/standalone_classifier/predictions_family_sensitive.tsv
```

Family calling defaults to a top raw-vote fraction and minimum margin of `0.30` each.
Standalone prediction can override them with `--family-vote-fraction-cutoff` and
`--family-vote-margin`. The selected pair is recorded in each prediction row and run summary. Prediction also writes
a `*.raw_vote_family_threshold_sensitivity.tsv` sidecar; it lists counts and family distributions
for all tested pairs, without claiming precision/recall on an unlabelled target set.

For example, evaluate a selected pair from the validation grid, then apply that pair to
target prediction explicitly:

```bash
python -B resource_library/adhesome_ml/classifier.py evaluate \
  --model runs/ml_family_v5_8/model \
  --validation runs/isolated_validation/validation \
  --family-vote-fraction-cutoff 0.30 --family-vote-margin 0.30 \
  --out runs/ml_family_v5_8/validation_report_030_030
```

Omitting the two threshold flags uses `0.30` for each. The v5.8 model is needed for
membership calibration; family calls themselves use only raw votes and evidence gates.
v5.4 through v5.7 models lack the required membership calibrator and are rejected with a
retraining message; existing outputs are not rewritten. v5.8 retains the family-rule
crosswalk combinations described below.

To evaluate a frozen model without retraining, use a new report directory:

```bash
python -B resource_library/adhesome_ml/classifier.py evaluate \
  --model runs/ml_family_v5_8/model \
  --validation runs/isolated_validation/validation \
  --out runs/ml_family_v5_8/validation_report
```

To inspect a different family-resolution tier, choose it explicitly and write a
separate report. The membership decision remains unchanged. Treat these as policy
scenario reports; do not select a tier from validation results and then describe the
same validation cohort as untouched confirmation.

```bash
python -B resource_library/adhesome_ml/classifier.py evaluate \
  --model runs/ml_family_v5_8/model \
  --validation runs/isolated_validation/validation \
  --family-similarity-profile sensitive \
  --out runs/ml_family_v5_8/validation_report_sensitive
```

Use the saved Stage 1 scans for target prediction; the candidate FASTA must match the
scanned sequences. A FASTA without saved scan evidence must first pass Stage 1.

```bash
python -B resource_library/adhesome_ml/classifier.py predict \
  --model runs/ml_family_v5_8/model \
  --fasta runs/target/handoff/external_candidates.faa \
  --evidence-dir runs/target/handoff/detection \
  --batch --out runs/standalone_classifier/predictions_family_v5_8.tsv
```

Earlier v1-v5.2 models must be retrained. Existing predictions are not overwritten.

Classifier policy 5.7 uses `resource_library/adhesome_ml/cdd_domain_library_v1/adhesome_family_rule_crosswalk.xlsx`
to create additional family-only signature-combination features. It uses CDD accessions
from the review sheet at priorities P1-P3 and configured family-pattern/accession links
from the full catalogue. Each CDD match is paired with its linked family identity rule's
required domain groups and any configured specific CDD pattern, domain order, copy and
length constraints. The feature vector records complete combinations and partial
architecture support, so CDD accession hits are not treated as a family call by
themselves.

The classifier does not use the workbook's proposed family/class text, same-protein
context, calibration counts or alias proposals as query features; the `Alias_Proposals`
sheet is ignored. The family model learns these combinations from calibration labels,
and the same extractor runs on independent validation and target sequences. Membership
training, membership calls and membership metrics exclude `family_signature:*` features.
Prediction TSVs include `family_signature_evidence_json` for observed accession/rule
combinations. The model freezes the crosswalk and family-rule configuration hashes;
retrain after changing either resource to use the revised signature definitions.

Use the standalone `predict` command above for FASTA classification. The main
target workflow has no `--target-ml-model` option and cannot skip its evidence-based
annotation, orthology and audit path.


## Integrated context-aware motif resume

Resume automatically passes `HANDOFF/Stage_1_output.xlsx` when present. Use `--stage1-output` for an explicit override, which must exist. Workbook contents and the current `adhesion_motif_library.xlsx` are hashed into the annotation recovery contract. Changes require a fresh annotation output.

`--scope adhesion_associated` (default) selects the 53 adhesion rules; `--scope all` selects the 347-rule master. Legacy `--motif-scope adhesion/master` remains supported. Adhesion annotations feed the audit; regulatory annotations and feature tables remain supplementary. Context_evidence and Evidence sheets are joined by motif rule ID. Stage 1 families/modules are hypotheses, and topology determines site compartment compatibility.

Exploratory k-mer discovery is disabled by default; standalone `family_motifs.py --discover` enables it.

```bash
python -B main/adhesome_workflow.py resume --handoff runs/target/handoff --context-dir returned/context --annotation-only --scope adhesion_associated --out runs/annotation_context_v2 --threads 4
```

The Stage 1 workbook is discovered from that handoff; no machine-specific path is needed. This command performs annotation only.


### Adhesion annotation exports by family

New motif runs write only `motifs/adhesion_motif_annotations_by_family/<family>.<hash>.tsv` plus `index.tsv` for adhesion annotation details. The index records family, filename and row count; families without hits have header-only tables. Neither `motif_annotations.tsv` nor `adhesion_motif_annotations.tsv` is generated.

The audit streams the indexed files and exports `Motif_annotation_files` as its supporting index instead of reconstructing a combined motif-detail sheet/JSON table. Existing combined inputs remain readable for legacy runs when the family index is absent. If the index exists, missing files, family mismatches and incorrect counts stop the audit. Existing run files are not deleted. Compact motif feature summaries and optional regulatory outputs keep their existing formats.

## Post-hoc calibrator annotation of candidate orthogroups

`maintenance/annotate_orthogroups_calibrators.py` does not rerun clustering,
phylogeny, or the audit. A target run now automatically reads its saved
OrthoFinder result, selects full orthogroups containing a Stage 1 candidate from
`candidate_HOGs.tsv`, and prepares `posthoc_orthogroups/candidate_orthogroup_fastas/OG*/input.faa`.
It then runs the initial strict reciprocal-best-hit annotator against the
configured calibration controls. These supplementary identity hypotheses do not
modify Stage 2 or the audited family calls. The standalone annotator also accepts
flat `OG*.fa`, `.faa`, `.fasta` files. Use original **unaligned** sequences.

Supply the complete calibrator FASTA and its matching label table. The current `validation/calibration.faa` and `validation/calibration_set.xlsx` provide 581 controls (234 positive and 347 negative). Labels are joined using exact FASTA IDs or unique pipe-delimited accession tokens; they are not used to rank BLAST hits. Workbook `class`, `accession`, `genes` and `protein_name` fields are retained. An optional `family`/`expected_family` label is exported when present; no family label is invented from a protein name. XLSX labels require openpyxl; searches require NCBI BLAST+ (`blastp`, `makeblastdb`).

The current transferred assessment is deliberately limited to **629 groups, 13,099 proteins, and 22 species** under `Test_workflow/integrin_adhesome_analysis/runs/main_run/species_phylogeny/groups`. These are selected species-phylogeny groups, not the full orthogroup library. A missing hit cannot establish absence from the original proteome or all orthogroups.

Forward searches compare each calibrator with **all available group members of each species together**, avoiding a forced best match within every orthogroup. Reverse searches compare those member sequences with **all calibrators**, including negative controls. Species are parsed from `species__protein` IDs; other layouts need `--species-map` with `protein_id` and `species` columns. Identical duplicate IDs within a group collapse; conflicting sequences or IDs assigned to multiple groups stop the assessment. Different IDs with identical sequences remain competitors and may produce ties.

Default thresholds in both directions are E-value <= 1e-5, identity >= 25%, query coverage >= 50%, and subject coverage >= 50%. Coverage uses each sequence's coordinate span divided by its full length, with one HSP per pair. These are configurable similarity screens, not guarantees of identical function. Raw best bit scores are ranked **before** coverage filtering; a weak best hit is not silently replaced with a lower-ranking passing hit. Equal-score ties and hits within `--min-bit-gap` (default 0) are ambiguous. BLAST's reporting limit spans the entire relevant database, retaining competition; sequence identity is separately recorded by full-length sequence equality.

`reciprocal_unique` means a unique reciprocal best match in the supplied target and calibrator panels. It does **not** establish one-to-one evolutionary orthology: missing competitors, paralogy and candidate-group selection remain limitations. Positive-control reciprocal pairs are identity hypotheses; negative-control reciprocal pairs are exclusion/review flags. A member's identity is not automatically transferred to every protein in its orthogroup. The post-hoc use of calibrator labels is annotation, not an independent accuracy test.

Target runs produce `posthoc_orthogroups/calibrator_annotation/orthogroup_annotations.tsv`,
`calibrator_species_matches.tsv`, `target_recovery_by_species.tsv`,
`target_recovery_summary.json` and `target_recovery_report.html`. Recovery is the
percentage of labelled positive calibrator identities with a strict reciprocal
match among the candidate orthogroup members for each target proteome and across
all configured targets. The report denominator is the positive-control count.
Treat the percentage as recovery of known control homologues in the selected
candidate orthogroups, not as confirmed biological identity or an unbiased
population sensitivity estimate. The main target report links to the detailed
recovery report. Calibration FASTA/labels and BLAST+ (`blastp`, `makeblastdb`)
must be available; without calibration controls the post-hoc stage is recorded as
skipped.

From WSL, run the implementation in the Thesis workspace against the transferred results:

```bash
cd /path/to/Thesis/integrin_adhesome_analysis

python -B /path/to/Thesis/integrin_adhesome_analysis/maintenance/annotate_orthogroups_calibrators.py \
  --groups-dir runs/main_run/species_phylogeny/groups \
  --calibrators validation/calibration.faa \
  --labels validation/calibration_set.xlsx \
  --out runs/main_run_calibrator_rbh \
  --threads 4
```

Add `--check-inputs` for read-only verification (no BLAST or file writes). Add `--resume` to the same command after interruption. Completed searches/databases are reused only when their hashes, inputs, code, thresholds, and tool versions remain compatible. Changed scientific settings require a new output directory. Timestamped command/species progress is printed; detailed BLAST output goes to command logs.

Outputs stay separate from the transferred results:

- `orthogroup_annotations.tsv`: all groups; primary `annotation_status` now describes homology support, with positive and negative names separated. `reciprocal_annotation_status` preserves the previous strict status and reciprocal counts. Human-representative evidence has separate columns.
- `member_calibrator_homology.tsv`: every pair returned in either BLAST direction, its thresholds, identity/coverage/scores, exact equality, control role, and independent reciprocal status. Weak hits remain visible with support=false.
- `human_representative_annotations.tsv`: every group, its human IDs, qualifying positive and negative calibrator names, and explicit missing/weak/conflicting evidence. Human IDs are identified by `homo_sapiens` in the species label (use that spelling in custom species maps). Default `--human-min-identity 70` means BLAST **percent identity**, not percent positive substitutions; the ordinary coverage/E-value criteria also apply. This threshold supplements, rather than replaces, the default 25% screen for other species. The maximum observed identity column is diagnostic and may include short alignments that fail coverage.
- `calibrator_species_matches.tsv`: every calibrator/species combination, including no hits, competing top IDs, reciprocal status, exact sequence equality, forward/reverse identity, coverage, E-value, scores and score gaps.
- `calibrator_map.tsv`, `member_map.tsv`: safe BLAST identifiers mapped back to original IDs, group, species, and trusted labels.
- `forward_*.tsv`, `reverse_all.tsv`: raw search evidence; normalized FASTAs, databases, command logs and hash-verified checkpoints support recovery.
- `summary.json`, `contract.json`, `tool_versions.json`: scope, counts, settings, input/code hashes and tool provenance.

No existing results are renamed, overwritten or used as a destination for this assessment. There are no automatic changes to main audit calls.

### Reannotate the completed searches without repeating BLAST

The original method scanned every group's `input.faa`, but exported only the best member for each calibrator/species and required a unique reciprocal hit for annotation. Version 1.1 preserves all returned member/calibrator pairs and adds a human-anchored homology report. Searching pooled species sequences retains every input record; orthogroup membership is restored from the original FASTAs rather than restricting every search to one small group.

Read-only inspection of the November 19 transferred run found human representatives in all 629 groups. The saved member sequences match all 13,099 original `input.faa` records. Existing reverse BLAST results contain 16 human/calibrator pairs with >=70% identity and >=50% coverage of both proteins: one positive control (KEAP1, OG0006301) and 15 negatives. Fourteen pairs are full-length identical (one positive and 13 negatives). The calibration panel is not a complete human proteome; human representation alone cannot guarantee a match to a control. These observations describe existing searches, not new inference.

From the Test_workflow bundle, reuse those searches into a **new** report directory:

```bash
python -B /path/to/Thesis/integrin_adhesome_analysis/maintenance/annotate_orthogroups_calibrators.py \
  --groups-dir runs/main_run/species_phylogeny/groups \
  --calibrators validation/calibration.faa \
  --labels validation/calibration_set.xlsx \
  --reuse-searches runs/main_run_calibrator_rbh \
  --human-min-identity 70 \
  --out runs/main_run_calibrator_homology_v1_1
```

This verifies input hashes, sequence IDs, species membership, saved search completion/hashes and reporting limits before generating reports. It launches no BLAST and creates no duplicate sequence databases. Source files remain unchanged. Tightening thresholds is supported; a looser E-value than the original search requires a fresh search, because absent hits cannot be reconstructed from saved results. Raw HSP output uses the original one-HSP-per-pair search and coverage calculation; reannotation does not change alignment sensitivity.

### Candidate-driven per-orthogroup FASTAs

For candidate runs, `maintenance/prepare_candidate_orthogroup_fastas.py` materializes each row in `runs/main_run/candidates/candidate_HOGs.tsv` as `OG.../input.faa`. It resolves Schistosoma and outgroup IDs against the run's raw proteomes and benchmark representative IDs through `benchmark/identifier_mapping.tsv`. When a group uses a `gene=` ID with transcript IDs in its source FASTA, the longest isoform is selected with a stable transcript-ID tie-break; `sequence_source_map.tsv` records each source protein and selection rule. `index.tsv` gives group membership and file hashes. `--check-only` validates every ID mapping before creating files.

For the prepared Test_workflow bundle, the candidate table resolves to 1,267 groups, 47,233 sequences and 1,079 groups with a human representative. The generated files are under `runs/main_run/candidate_orthogroup_fastas/`. These inputs cover more groups than the separate 629-group species-phylogeny subset.

To run the **initial strict reciprocal-best-hit annotation** over this candidate-driven panel, use a new output directory and `--initial-rbh-only`. The older `runs/main_run_calibrator_rbh` searches cover the 629-group phylogeny subset and cannot be reused for this expanded panel.

```bash
python -B /path/to/Thesis/integrin_adhesome_analysis/maintenance/annotate_orthogroups_calibrators.py \
  --groups-dir runs/main_run/candidate_orthogroup_fastas \
  --calibrators validation/calibration.faa \
  --labels validation/calibration_set.xlsx \
  --initial-rbh-only \
  --out runs/main_run_candidate_rbh_initial \
  --threads 4
```

The preparation step only constructs FASTAs; this command is the separate reciprocal BLAST analysis and has not been run here.

The post-hoc annotator applies the same stop-marker normalization as reference preparation: remove one terminal `*`, mask any remaining internal `*` as `X`, and records affected protein IDs/counts in `sequence_qc.tsv`. It does this on normalized in-memory/working FASTA copies; source orthogroup FASTAs remain unchanged. Use `--check-inputs` on the same command to validate all groups and calibrator labels without launching BLAST or creating output files.
