# Integrin-adhesome reference manual

Use this manual to understand inputs, assignment criteria, output fields and report denominators. For runnable examples, see the [workflow guide](WORKFLOW.md). For recovery and resource updates, see [maintenance](MAINTENANCE.md).

## Contents

- [Scope and source layout](#scope-and-locations)
- [Resources and defaults](#current-resources-and-stable-defaults)
- [Stages and evidence](#stages-and-evidence-interpretation)
- [Reference panels and orthology](#target-references-orthology-and-reference-panel-expansion)
- [Orthogroup benchmarking](#benchmark-scope-acceptance-and-weights)
- [Calibration and validation](#calibration-validation-and-reporting-contracts)
- [Outputs and evolutionary evidence](#final-exports-and-optional-evolutionary-interpretation)
- [Architecture review](#architecture-review)

## Scope and locations

The workflow reconstructs putative adhesome-associated protein families from
protein sequences and computational evidence. It accepts a general set of target
proteomes and preserves broad, supported and provisional hypotheses for external
follow-up. It does not require experimental annotation for strong computational
family or scoped protein-name assignments. Computational support does not itself
demonstrate physical complex membership, interaction or biological function.

| Location | Purpose |
| --- | --- |
| `main/adhesome_workflow.py` | Staged start, resume, continue, reference calibration, orthology, benchmark, audit and recovery |
| `main/run_pipeline.py` | Isolated validation or production target branch alongside a calibration self-test |
| `main/report_audits.py` | Reports from completed standalone calibration/validation audits |
| `resource_library/scripts/`, `resource_library/schisto_adhesome/`, `main/pipeline_paths.py` | Shared runtime modules and path resolution |
| `resource_library/detection/` | Protein preparation, Pfam scans, paired reference search and recruitment |
| `resource_library/motif_annotation/` | Returned external context and motif annotation |
| `resource_library/orthology_phylogeny/` | Reference preparation, OrthoFinder, benchmark and optional integrated trees |
| `resource_library/annotation/` | Final audit implementation and curation evidence |
| `validation/` | Labelled calibration and validation inputs and numerical calibration resources |
| `config/`, `resource_library/templates/` | All editable settings/rules; evidence templates remain resources |
| `maintenance/`, `tests/` | Explicit experiments, maintenance utilities and synthetic tests |
| `inputs/`, `runs/` | User inputs and generated analysis products; not documentation cleanup targets |

The software runs from its bundle root. Keep inputs and saved results in their own directories and use the actual paths when reading outputs from another installation. Each run records its input and configuration hashes.

The [independent family phylogeny bundle](../../independent_family_phylogeny/README.md) starts from explicitly selected orthogroups. Integrated family phylogeny starts from the candidate audit and prepared orthology evidence.

### Configuration and paths

The `config/` subdirectories hold detection libraries, audit rules, motif policy, orthology settings and output schemas. `main/` contains the supported command-line entry points. `resource_library/` contains reusable resources and their implementations. `maintenance/` contains the explicit update and recovery utilities.

The `config/layout_paths.json` compatibility map resolves recorded legacy paths. A saved run may accept a documented layout-only change. Scientific rules, reference membership and tool formats are checked through their respective manifests.

## Environment and protein inputs

Full analysis uses Linux/WSL/HPC and the `adhesome-workflow-v1` Conda environment.
The specification pins Python 3.12, HMMER 3.4, BLAST+ 2.16.0, OrthoFinder 3.1.5,
MAFFT 7.526, trimAl 1.5.0, IQ-TREE 2.4.0, Biopython 1.85 and openpyxl 3.1.5.
`config/requirements.txt` supplies Python packages, not the external executables.
MEME is optional; external topology/localization services are not bundled.
Resume saved inference with its original tool versions and environment.

Target configuration uses a `proteomes` list with `code`, `species`, `assembly`,
FASTA `path` and `source_url`. Supply `protein_gene_tsv` when you have a verified
map. An optional `gene_regex` can extract the gene ID using its first capture
group. See [targets.example.json](../config/targets.example.json). Use complete
protein proteomes and unique species codes without `__`. Preparation applies
sequence QC, selects deterministic representatives and exports `Code__gene_id`
identifiers. Input preflight checks headers, duplicate IDs, mappings and residue QC.

[targets.validation.corrected.json](../config/targets.validation.corrected.json)
is retained only as a historical staged mixed-target example. It contains a
validation species and must not be used as an isolated production target config.

## Current resources and stable defaults

| Resource | Current role |
| --- | --- |
| `config/detection/family_rules.json` | 222 discovery family entries |
| `config/annotation/family_rules.json` | Canonical 222-family Stage 2 configuration |
| `config/annotation/family_identity_rules.json` | Canonical 197-rule identity library |
| `config/annotation/family_set_registry.json` | 159-set coverage/QC registry; not a production confidence cap |
| `config/annotation/stage2_evidence_rules.json`, `config/annotation/audit_policy.json` | Executable evidence profiles and audit policy |
| `config/detection/adhesome_pfam_manifest.csv` | 308 unique Pfam models |
| `resource_library/detection/databases/pfam/adhesome_v1.0.hmm` | All 308 GA-thresholded models; fallback split empty |
| `config/detection/adhesome_component_crosswalk.csv` | 230 component records |
| `resource_library/detection/references/adhesome_v1.0/` | Paired curated search/competition panel, 354 forward and 425 reciprocal records |
| `config/motif_annotation/adhesion_core.json` | Default 53 adhesion-associated scan rules |
| Motif master JSON in `config/motif_annotation/`; source workbooks in `resource_library/motif_annotation/Motif_library/` | Optional 347-rule master scope |
| `config/isolated_workflow.json` | `expanded`, `calibrated_v1`, fixed orthogroup context coefficient 1.0, full benchmark, optional identity resolution disabled |

The main algorithm remains **`calibrated_v1`**. Library expansion did not enable
stricter global thresholds. Calibration-derived inspection/no-auto-promotion
restrictions have been removed from active libraries and are not recreated from
historical registry QC fields. `precision_v1` is an explicitly selected development
comparison. It is not a routine default. `src`, `Src` and `SRC` normalize to `Src`;
`SCR` is not an alias.

`expanded` selects the current canonical family/identity pair together. The
compatibility selector `original` uses current files; it does not restore deleted
historical libraries. Historical comparisons must use a saved configuration
snapshot. Pipeline release version 1.0 is separate from resource schema versions,
model accession versions and historical source filenames.

The 38-model HMM expansion preserved the original 176 model records, versions and
GA thresholds. It does not add observations to old scans. The receipt is
[pfam_expansion_20261026.json](../maintenance/pfam_expansion_20261026.json).
Component-reference label provenance predates the latest family catalogue and
needs a separate verified refresh. The current classifier calibrates binary
adhesome membership only; named-family assignments use evidence-gated raw Random
Forest vote fractions and margins, not family probabilities. Computational family
support remains available without a numerical family-identity probability model.

## Stages and evidence interpretation

Target-mode staged flow:

```text
protein preparation -> Pfam/reference detection -> supported/provisional handoff
  -> external predictor return -> context and motif annotation
  -> automatic reference preparation/panel -> orthology -> benchmark -> final audit
  -> optional phylogeny
```

Calibration and validation use a separate evaluation flow:

```text
protein preparation -> detection handoff -> returned context and motif annotation
  -> reference preparation -> annotation-only audit and performance report
```

Calibration and validation do not run OrthoFinder, orthology benchmarking or
phylogeny. The target workflow retains the complete orthology and benchmark path;
its phylogeny remains optional.

Stage 1 is broad recruitment, not a definitive identity classifier. Its handoff
retains alternatives for the same protein, including fibronectin-like hypotheses.
Hypothesis-row counts can exceed unique candidate counts. Topology, localization
and phylogeny are deferred to the resumed workflow; detection does not call
external predictor services.

The final audit refines the same protein pool, preserves original alternatives
and collapse/recovery counts, and cannot invent proteins or unobserved domains.
Architecture/orthology/motif/localization maxima are 4/3/2/1. Full architecture
with sufficient orthology can yield grade A, full architecture without enough
orthology grade B, partial architecture with orthology provisional C, and
insufficient architecture unassigned D. Family-specific diagnostic and identity
gates still apply. Shared kinase, PH, LIM, FERM or FN3 domains alone do not resolve
every specific family or paralog. Missing experimental evidence is not a downgrade.
Optional CDD is not an extra cap unless the family rule requires it.

Positive adhesome controls contribute classification/calibration truth. Hard and
background negatives are exclusion gates, never positive family training classes.
Qualifying negative matches are dropped from final assignments and retained in
`negative_control_exclusions.tsv`; a generic shared domain is insufficient for
exclusion. Retained plus excluded records must account for the Stage 1 protein
pool. Stage 1 misses remain in evaluation denominators.

### Detection availability fields

| Field/value | Interpretation |
| --- | --- |
| `order_check=not_applicable` | Single-type/repeat rule; there is no distinct domain-type order to test |
| `order_check=not_configured` | A multidomain order constraint was not configured; not a passing check |
| `order_check=incomplete_or_reordered` | Configured order was not recovered |
| `similarity=supported` | A qualifying exact-family labelled reference hit exists |
| `similarity=no_qualifying_hit` | Verified search and exact-family references exist, but no hit qualified |
| `similarity=not_tested` | Use its reason to distinguish absent family references from undocumented search completion |
| `reciprocal=not_tested` | Often no qualifying forward hit exists for a reciprocal assessment |
| `reciprocal=not_supported` | Forward support exists but reciprocal family agreement was not recovered |

Reason/coverage fields, run-local paired-search manifests and reference hashes
separate missing evidence from negative evidence. Parent/related-family context
does not become independent subfamily support. `reference_coverage.csv` and the
handoff `reference_coverage.tsv` expose gaps. Adding downstream orthology proteomes
does not retroactively add detection BLAST references or hits.

Crosswalk domain overlap is a component hypothesis, not identity evidence. The
component panel has reviewed gene/taxon-verified records, tied-accession handling,
catalogues, coverage reports, `reference_lock.json` and expansion provenance.
Unresolved positive component hits remain provisional
`component_reference_candidate` records; they pass external return but are
excluded from heterogeneous pooled family motif discovery. The optional
242-accession `HsaAdhesomeReferencePanel.faa` plus scope/hash sidecar is a targeted
human panel, not a complete proteome or evidence of absence. Do not represent it
as an additional human species beside a complete proteome for that taxon.

### CDD and motifs

Returned CDD evidence keeps the provider's hit category, accession, sequence coordinates, E-value, bit score and available model cutoff or coverage. The audit reads family-specific CDD support from the selected hits and applies the relevant family rule. A diagnostic hit requires a recorded Specific category (or a documented legacy specific-only export), an accession and satisfaction of any reported cutoff. Non-specific and superfamily hits can describe domains or shared architecture. A superfamily accession alone cannot resolve family identity. Overlapping Pfam and CDD hits may describe the same footprint and should be interpreted together.

The default adhesion scope combines 53 core motif rules with the collagen precursor rule and the shared evolutionary motif register. Stage 1 hypotheses provide family/module context. The scanner checks compatible domain architecture, sequence region and topology or compartment at the candidate locus. The optional all-motif scope adds context-compatible general regulatory motifs.

For example, RGD requires a compatible extracellular ligand context, LDV requires a mapped fibronectin CS1/IIICS interval, and encoded GxPGER requires collagen repeat context. The proline in GxPGER is a potential hydroxylation site. An integrin β tail motif requires the corresponding tail region and family architecture. The family-level exports retain coordinates, original variant IDs and accepted context. Shared or redundant patterns at the same locus can contribute to one annotation.

Only accepted short motifs contribute to motif scores. Regional or catalytic observations remain supporting evidence. Alignment-based conservation or positional homology can be evaluated separately with the [candidate motif network](../../candidate_motif_network/README.md).

## Target references, orthology and reference-panel expansion

Ordinary raw reference FASTAs and applicable GFF/gene maps belong in the directory supplied with
`--reference-raw`. FASTA/gzip variants are accepted. Gene preparation uses
matching `Code.protein_gene.tsv`, explicit `gene=ID`/`gene:ID` headers or already
prepared `Code__gene_id` headers. A `protein_gene.tsv` is optional; when provided
in the target config or beside a reference FASTA, it drives gene grouping. When
absent, preparation uses configured/header gene tags and conservative repeated
suffix conventions, then CD-HIT clustering (`-c 0.98 -aS 0.90`) as the fallback.
Sequence QC uses minimum length 30, ambiguous fraction <=0.05 and maximum
ambiguous stretch 20, and records invalid residues and duplicate-ID resolution.
The longest QC-passing representative per inferred gene/cluster is retained.
Automatic preparation writes panel JSON; manual JSON editing is not a required
pause after external return.

Open_Orthobench benchmark proteomes pass through this same preparation and QC.
Their `protein_gene.tsv` sidecars are optional; without them, header/suffix
inference and the CD-HIT fallback determine gene groups. With all 12 benchmark
files present, target-mode orthology uses them as the OrthoFinder core, then
assigns all user-selected targets and reference proteomes. Validation/calibration
instead run an annotation-only audit and a reference-label performance report;
they do not run OrthoFinder. Read the target benchmark-core and optional
species-tree procedure in `docs/WORKFLOW.md` before running.

Reference calibration means adding appropriate reference proteomes to a new
panel/inference and comparing that result. It does not rename parameters on an
already inferred partition or silently mutate an existing panel. Fibronectin-like
references/hypotheses follow the same export, return and expansion path.

## Benchmark scope, acceptance and weights

The default is the original Open_Orthobench scorer with `all` scope. Original
proteomes and ground truth are supplied under:

```text
input/reference_raw/BENCHMARKS/
  Input/                         # 12 original FASTAs
  RefOGs/                        # RefOG001.txt ... RefOG070.txt
    low_certainty_assignments/   # supplied uncertainty exclusions
```

The original protocol expects 12 proteomes, 70 RefOGs, 1,945 memberships and
251,378 input proteins. Do not replace them with modern proteome releases,
rename their IDs, invent gene mappings, or derive ground truth from predictions.
Custom curated data require explicit `custom` protocol selection. Original
benchmark protein units are not collapsed to guessed genes. Benchmark-only
normalization removes one terminal stop and encodes internal stops as X in
prepared copies, with positions/hashes in `sequence_qc.tsv`; raw inputs stay
unchanged and scoring verifies the same declared processed sequence scope.

The explicit alternative `adhesome` scope invokes
`resource_library/orthology_phylogeny/scripts/adhesome_benchmark_subset.py`. It needs a curated
selection TSV with `refog`, `family`, `curation_source`, `curation_status=curated`.
Use [adhesome_refog_selection.tsv](../resource_library/templates/adhesome_refog_selection.tsv).
Several reference groups may map to one family, but truth groups are never
merged. Fibronectin-like scopes are eligible where curated associations exist;
FN3 domains alone do not create ground truth. Missing, empty or invalid selection
does not fall back to full scoring. A full-benchmark failure never auto-selects
the subset.

Both scorers retain complete predicted membership within the benchmark-proteome
universe. Foreign members and members of unselected truth groups still penalize
incorrect merges. Proteins in unlabelled non-benchmark taxa are outside that
comparison universe, not automatically false positives. Original uncertainty
exclusions remain RefOG-specific. OrthoFinder 3.1.5 root output is selected from
`Orthogroups/Orthogroups.tsv`; older root/node table conventions remain version
aware. Optional `cohort-lca` chooses the smallest species-tree node containing
the full benchmark cohort by taxonomy, never by the most favorable score.

Acceptance requires unrounded **pairwise precision >=0.80 and F1 >=0.70** under
`config/orthology_phylogeny/benchmark_policy.json`. No extra recall or exact-group
threshold is implied. Here precision means PPV, not area under a precision-recall
curve. Input validity and quality acceptance are separate. A historical result
(precision 0.4003824, recall 0.8345527, F1 0.5411462, 20/70 exact groups) is a
quality-rejected result, not a defect repaired by changing scoring formulas.

`quality_rejected` reports retain measured scores and do not export accepted
benchmark weights. The audit can finish despite missing/rejected/failed optional
benchmarking. An accepted score may weight orthogroup context only; it cannot
override architecture, identity or negative gates. Subset family weights apply
only to that exact tested family, and zero remains zero. Untested families have
an explicit neutral/unvalidated baseline. Aggregate F1 is not a protein identity
probability. Routine isolated runs freeze the context coefficient at 1.0 and do
not silently refit it from benchmark or validation scores.

## Calibration, validation and reporting contracts

The frozen isolated calibration population has 581 records: 234 positives,
119 hard negatives and 228 background negatives. The labelled validation table
selects 1,737 IDs: 902 positives and 835 negatives from a 1,810-record FASTA.
The other 73 are explicitly reported as unlabelled exclusions. These populations
are different from older 235-positive mixed reference-panel controls; historical
metrics from different cohorts are not interchangeable.

Calibration and validation branches share a frozen algorithm/configuration
contract but have separate inputs, candidate IDs and returned evidence. They run
the audit and reference-label reports without orthology. Production targets
retain the full orthology workflow in a separate branch. A branch cannot mutate
another branch's results.
Production target config rejects evaluation-control codes/IDs. Exact calibration/reference/training
overlap and prior rule-development inspection limit independence claims, even
when exact matches are absent. Preserve overlap-free strata and label coverage.

Report Stage 1 recruitment, supported assignments and provisional annotations
separately. PPV=TP/(TP+FP), recall=TP/(TP+FN), F1=2TP/(2TP+FP+FN). Undefined
denominators remain null/blank/`n.a.`. A wrong accepted family can be a correct
membership call but a family FP and FN. Unmapped expected-family labels are
excluded only from family correctness and explicitly counted. Exact protein,
paralog or isoform naming accuracy is not established by membership F1.

Reports retain exclusions/ablation, missed positives, wrong family calls, family
micro/macro metrics, species/length/negative-class strata and calibration/reference/
training overlap. Evaluation labels are joined after inference, not supplied as
prediction evidence. Known-negative exclusion performance is distinguished from
generalization to unseen homologues. The Open_Orthobench score measures groups,
not the independent correctness of a family name.

New isolated validation runs/resumes automatically generate
`validation/reports/validation_review.html` and `.md` after audit. If calibration
finishes later, its comparison is refreshed without rerunning either analysis.
`stage_performance.tsv` compares Stage 1 recruitment, pre-exclusion Stage 2
annotation and supported Stage 3 calls on the same labelled cohort. The post hoc
report shows proposal-only and cumulative scenarios, plus changes in false
positives and false negatives. `candidate_changes.tsv` records candidate-level
evidence and review flags. Unlabelled family identities are tracked separately
from the membership denominator.

When a compatible benchmark panel is present, validation can add unique
reciprocal-best matches of human-derived negative controls. The report retains
their source identities and scope under `validation/negative_homology/`.
These are benchmark-derived controls, with RBH support at the documented scope.
Use a separate reporting command to compare standalone audit replays.

## Final exports and optional evolutionary interpretation

`Stage_1_output.xlsx` retains broad recruitment hypotheses. The final
`Stage_2_output.xlsx` uses the audit workbook schema and includes actual panel
species. `audited_family_assignments.tsv` is the compact equivalent. Final
`putative_audited_family`, `protein_name` and `assignment_confidence` avoid duplicate,
unused/empty and MULocDeep columns. Supporting outputs include
`joined_evidence.tsv`, `negative_control_exclusions.tsv`, rule/gate traces,
`annotation_decisions.tsv`, `cdd_specificity_audit.tsv`, `family_set_review.tsv` and
`family_configuration_reconciliation.json`. Detailed adjudication stays outside
Excel to avoid cell truncation. Configuration snapshots and workflow manifests
record the exact evidence/rules used.

Phylogenetic inference (`--phylogeny`) and identity resolution from existing trees
(`--phylogenetic-identity-resolution`) are separately optional and disabled by
default. Neither may prevent the family audit from completing. Integrated family
tree preparation selects audited A/B/C candidates by family, keeps candidates
without orthologues, and adds linked reference members without an arbitrary cap.
It excludes grade D and negative-excluded proteins. This differs from the sibling
standalone bundle's complete explicitly selected orthogroups.

Optional identity evidence requires exact protein/sequence/tree hashes, curated
reference labels and supported pure clades. The current adapter checks at least
two reference proteins from two taxa, SH-aLRT >=80 and UFBoot >=95; these are
screening criteria, not calibrated probabilities. Subfamily, ortholog/co-ortholog,
paralog and duplication interpretation additionally need declared lineage scope,
justified rooting and reconciliation provenance. An arbitrary display root and
family concordance cannot transfer a vertebrate paralog name. Outcomes preserve
family support separately from `identity_supported`,
`family_supported_subfamily_unresolved`, `conflicting_identity` and
`identity_unresolved` at the reported scope.

See [WORKFLOW.md](WORKFLOW.md) for the operational commands and
[MAINTENANCE.md](MAINTENANCE.md) for recovery limitations and library upkeep.

The isolated workflow runs post hoc Pfam/CDD refinement after the audit. The standalone command also reads a completed Stage 2 workbook or
audit TSV. It produces separate proposals for unresolved, provisional and
ambiguous species/protein records while preserving original family names,
support, grades, probabilities and all source evidence. Its review tiers are
not audit grades or calibrated probabilities. Supported assignments and explicit
negative exclusions are retained. See the
[post hoc guide](../../schisto_pfam_cdd_reclassify/README_local_Pfam_CDD_reclassification.md)
and the `refine-unresolved` command in the workflow guide.


## Architecture review

The optional architecture audit starts with a saved Stage 2 audit and publishes final putative annotations in a separate directory. It evaluates N-to-C domain order, copy number, coverage, and the distinction between complete, shared and fragmented architectures. It records the source of each reference, profile and divergent pattern.

Its default sources include a frozen [literature-linked public reference panel](../config/annotation/architecture_reference_panel.tsv), [manually curated positive-control architectures](../config/annotation/architecture_positive_control_reference.tsv), reviewed family and CDD profiles, and a divergent architecture inventory. Public references include closely related comparison families. Review the per-run manifest for the sources used and overlaps with calibration controls.

| Evidence | How it can support an assignment |
| --- | --- |
| Literature-linked and curated architecture | A reviewed family-specific architecture or profile can support a specific family call with a review confidence label. |
| Specific CDD evidence | A family-specific hit can resolve a subfamily when the observed architecture is compatible with the family or shared umbrella. |
| Complete Pfam architecture | A complete ordered architecture with family-specific literature support can resolve a family when CDD lacks a differentiating signature. |
| Reviewed divergence and orthogroup context | A compatible core with a documented extra feature can receive a feature-qualified family label. A fragment may receive a domain-containing candidate label. Competing architectures can remain broad or unresolved. |

`architecture_match` describes the architecture as `exact match`, `exact but divergent`, `partial`, `partial with extra feature substitution` or `not match`. Review confidence and naming scope are separate fields. Embedded domains, overlapping hits and incomplete annotations can affect that interpretation.

The compact result is `final_architecture_annotations.tsv`. Use `architecture_audit_evidence.tsv`, `architecture_review_checklist.tsv` and `orthogroup_architecture_subgroups.tsv` to see the evidence and competing architectures. Additional provider results can be supplied as a coordinate-based table. Use `--fetch-interpro` only for an explicit online refresh, or `--reference-architectures` for a curated external snapshot. See the [command examples](WORKFLOW.md#final-architecture-audit-and-calibration-homologue-recovery).

An optional homology report compares Stage 2 and reviewed calls on the same calibration homologues across target species and grades. A match to a negative control is a review signal. Overlap with reference/control libraries limits interpretation as independent validation.

## Molecular reconstruction and weighted evidence

The optional `post-analysis` command takes a saved Stage 2 audit or a manually reviewed candidate library. The source audit and original post-hoc proposals remain traceable. The curated reference registry includes the existing 98 mechanistic templates, their literature links and conditional requirements, reviewed functional tiers, candidate-specific overrides and exact role definitions. A new source-reviewed mechanism can be supplied through an updated registry. Literature co-mentions require curation before they enter the template library.

The species panel is derived from the current input. Portable family aliases and sequence-supported architecture assignments provide functional classification for new target species. The current orthology report or embedded audit assignments establish orthogroup membership. Prior candidate-specific evidence is reused only for matching reviewed molecular identities and sequence contracts. A separate `consensus-network` command projects curated reference-family interactions onto the current orthogroups and independently assesses candidate-specific mechanism compatibility. See the [workflow guide](WORKFLOW.md#orthogroup-consensus-network).

The workflow preserves all reviewed candidates in the candidate library, including incomplete and unresolved models. Tier-eligible candidates and explicitly curated molecular nodes enter the network. Same-species pairs use mechanistic endpoint roles and reviewed family/subtype scope. Historical curated edges and their stable identifiers are retained when their endpoints are eligible. New candidates receive traceable proposed mechanisms; alternative candidates and conditional regulatory states remain visible. A catalytic domain, a recognition motif or membership in the same orthogroup can support an applicable molecular requirement. A pair-feature assessment independently evaluates the configured complementary features.

The node weighting retains 40 architecture points, 35 functional-domain points and 25 functional-sequence/catalytic-motif points. Observations use 1 for supported requirements, 0.5 for partial support, 0 for an assessed non-recovery or context conflict, and null for unassessed evidence. Nonapplicable requirements are excluded from the component denominator. Coverage is reported alongside observed support. A checksum-verified reconciled release can supply reviewed component scores and assessed capacities when its evidence contract and the candidate's sequence and identity match. Candidate-specific sequence coordinates are verified before retaining motif loci. The JSONL requirement ledger records the evidence and mixed or unresolved states underlying each score.

Endpoint support and pair-feature compatibility have separate assessment scopes. Conditions such as nucleotide state, phosphorylation and mechanical force are explicit mechanistic requirements. Missing experimental observations carry no score penalty. The weighted network describes testable computational molecular hypotheses. Its scores are evidence indices and do not estimate interaction probabilities.

The [workflow guide](WORKFLOW.md#molecular-systems-reconstruction-and-evidence-weighting) lists the inputs, outputs, checkpoint controls and local commands. The curated reference can be regenerated with the `freeze` subcommand of `resource_library/post_analysis/build_adhesome_reference.py` using the reviewed workbook, original templates, node/edge evidence and candidate FASTA.

## Standalone classifier provisional family gate (rule_anchored_provisional_v1)

The standalone classifier policy enables `direct_rule_provisional` in `config/ml_classifier/classifier.json`. The main workflow does not invoke this random-forest or provisional classifier gate; its target path continues through Stage 2, orthology and the evidence-based audit. When run independently, configured membership cutoffs and sequence exclusions precede family assignment. Unique complete sequence identity rules can emit provisional specific calls despite RF disagreement; duplicate aliases collapse, conflicting children resolve only to a unique allowed common parent, and unrelated conflicts abstain. RF-only resolution retains its evidence and scope checks. These calls do not establish orthology or replace complete Stage 2 resolution.

Rescue-only rules and rules requiring curated NCBI-specific hits cannot directly assign from inferred CDD-fragment similarity. The classifier currently has no configured sequence exclusions: `sequence_exclusions` is empty. Explicit sequence-feature predicates can be supplied as objects with `id` and `all_features` (feature-to-minimum-value mapping). Expected negative-control labels are never exclusion inputs.

New fields record provisional status, direct-rule calls, rescues, previous RF assignment, RF disagreement and per-rule observed features/unmet constraints. Rule calls have no assignment RF score; top RF votes remain diagnostics. Existing membership predictions and feature schema are preserved; output schema is `provisional_family_v1`. Setting `direct_rule_provisional` to false restores RF-only routing. No threshold was selected using validation.

The report retains exact rule recall, RF top-1 and top-3 diagnostics, accepted
family metrics, direct calls, rescues, coverage, exact F1 and exclusion counts.
Use the [classifier guide](../resource_library/adhesome_ml/README.md) for training,
validation and prediction commands.
