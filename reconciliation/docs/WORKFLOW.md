# Reconcile homology results with an adhesome audit

Use this adapter after completing [reciprocal BLASTP](../../homology_retrieval/RBH_README.md) and the [main target audit](../../integrin_adhesome_analysis/README.md). The adapter creates a candidate catalogue and a tree-input library. Run the [independent tree workflow](../../independent_family_phylogeny/README.md) separately when ready.

## Inputs

- A completed homology run and its original input root for verification.
- The main final audit directory, containing `workflow_manifest.json`, `audited_family_assignments.tsv` and `negative_control_exclusions.tsv`.
- The main handoff and prepared target FASTAs. The adapter usually reads their paths from audit provenance. Use `--handoff PATH` if the handoff was moved.
- The family crosswalk. The default uses curated `family_set` labels from the
  calibration-positive library as well as explicit aliases for earlier runs.
  New labelled family FASTAs are picked up from the completed homology run. Use
  `--crosswalk PATH` to define your own mappings for other reference libraries.

## Plan and prepare

Run from the repository root `Thesis/`. This structural check can run in a fresh clone:

~~~bash
python -B reconciliation/reconcile_candidates.py --dry-run --clean-state
~~~

To plan a reconciliation of your actual inputs, supply the options below without `--prepare`. Add `--prepare` to create a new library after reviewing the plan.

~~~bash
python -B reconciliation/reconcile_candidates.py --prepare \
  --homology-run homology_retrieval/results/homology_run \
  --homology-inputs homology_retrieval \
  --audit integrin_adhesome_analysis/runs/targets/target/downstream/final \
  --out independent_family_phylogeny/library_reconciled
~~~

## Verify and run the tree library

~~~bash
python -B reconciliation/reconcile_candidates.py --check \
  --out independent_family_phylogeny/library_reconciled

python -B independent_family_phylogeny/check_library.py \
  --library independent_family_phylogeny/library_reconciled

python -B independent_family_phylogeny/run_phylogeny.py \
  --library independent_family_phylogeny/library_reconciled \
  --run-name reconciled_trees --mafft-threads 4 --iqtree-threads 2
~~~

The last command shows the inference plan. Add `--execute` to build the trees. Add `--resume` after interruption and retain the original options. For alternative aligners, trimming and status files, see the [family phylogeny workflow](../../independent_family_phylogeny/docs/WORKFLOW.md).

## Reconciliation rules and files

- The target cohort is the actual RBH target-proteome list, with no fixed species
  quota. Main validation/calibration panels are not target candidates.
- All main `family_supported` and `provisional_family` calls in that cohort are
  retained with their original tier. RBH-only candidates retain their recorded
  RBH status, including augmented-reference or reference-only provisional status.
- Explicit hard/background-negative exclusions apply to both candidate sources.
  A main architecture failure alone is not treated as a negative-control match.
- Original IDs are joined through the recorded gene/isoform maps and exact amino
  acid sequences. Version suffixes are not stripped to invent matches. Identical
  alternate isoforms of the same mapped gene share one tip; different isoform
  sequences remain separate. Different genes/taxa with identical sequences are
  retained separately. A disagreement in an accepted main protein's source
  sequence stops preparation rather than replacing that sequence.
- Family disagreements are visible in `family_conflict`. A target may occur in
  each explicitly claimed family tree for investigation; no winning assignment
  or confidence promotion is inferred by reconciliation.
- A reference set with no family mapping retains its accepted candidate and hit
  evidence. The run summary lists these sets under `unmapped_reference_sets`.
  Tree inputs use the family mappings available for the run.
- Original source bytes are untouched. FASTA parsing normalizes letter case,
  whitespace and terminal stop markers; internal stops in tree inputs are
  refused. Source-file and normalized-sequence hashes are recorded separately.

`library_reconciled/` contains:

| File | Purpose |
| --- | --- |
| `reconciled_candidates.faa`, `candidates.tsv` | Full accepted-main/RBH target union and unchanged source annotations |
| `rbh_main_reconciliation.tsv` | Every unique RBH input's ID match, main decision and exclusion status |
| `rbh_supporting_evidence.tsv` | Original accepted query/hit evidence rows |
| `family_summary.tsv` | Mapped family coverage, counts and preparation/skipping reason |
| `negative_exclusion_gates.tsv`, `excluded_candidates.tsv` | Applicable original negative rules and candidates removed by them |
| `sequence_conflicts.tsv` | Different isoforms or sequence-release disagreements |
| `<family>/input.fasta`, `<family>/tips.tsv` | Tree input and exact tip-to-source mapping |
| `library_manifest.json` | Source/output hashes, settings, counts and provenance |

The prepared library is sufficient to run the independent trees; the main and
RBH installations are needed only to rebuild it. Recorded orthogroup IDs remain
context from the main audit, not new orthology/duplication evidence. The existing
`annotate_branches.py` expects original OrthoFinder identifiers and complete OG
membership; do not apply it directly to the short-ID reconciled library. A
separate mapping/evidence validation is required before branch-level claims.
