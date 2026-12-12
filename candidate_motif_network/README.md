# Candidate-specific motif and evolutionary evidence

Evaluate motif loci against a candidate's sequence region, domains and compartment. The network reports which observations support a proposed interaction and which criteria still need evidence.

- [Run the workflow](#run-the-workflow)
- [Interpret context and scores](#interpretation-and-scope)
- [Find the outputs](#outputs)
- [Review evolutionary evidence](#evolutionary-motif-context)

Use Python 3.10 or later. Prepare family FASTAs and the matching DeepTMHMM, DeepLoc, SignalP and NCBI Batch CD-Search files. The [main workflow handoff guide](../integrin_adhesome_analysis/docs/WORKFLOW.md#return-external-evidence) lists the accepted external evidence filenames. This tool uses those existing predictions to evaluate the bundled evolutionary blueprint.

## Run the workflow

From `Thesis/candidate_motif_network`:

```bash
python -B run.py \
  --fasta-dir /path/to/family_fastas \
  --context-dir /path/to/returned_context \
  --out /path/to/new/candidate_motif_evidence
```

Use `--stop-after prepare|context|scan|network` for individual stages; rerun with
`--resume` to reuse completed stages. Every source, policy, module and completed
output is SHA-256 checked. Changed inputs/code require a new output directory.
Incomplete stage products can be recomputed on resume; sealed outputs are never
silently replaced. Supply additional FASTA roots with repeated `--fasta-dir`.
Do not combine unrelated historical runs just to fill missing candidates.
An explicit `--atlas` selects that file instead; a legacy atlas without an
`evolutionary_motif_library` still runs the original screens but has no evolutionary
patterns to evaluate. Use a **new output directory** for this version; old run
contracts cannot be resumed under changed code or policy.

Optional `--evidence reviewed.json` accepts a list of reviewed component records:
`scope` (`feature`, `node`, or `edge`), `id` (protein ID or Edge_ID), `rule_id`
(feature scope only), `component`, `status` (`pass`, `fail`, `unknown`), `source`,
and `sequence_sha256` (mapping each endpoint protein ID to its sequence SHA-256).
Feature/node records require the candidate hash; edge records require both endpoints.
These records can satisfy otherwise unresolved requirements, but cannot override a
computed failure. Use a new output directory when adding evidence. Reviewed evidence
is retained in JSON/node/edge outputs.

## Interpretation and scope

Candidate IDs match exactly. Conflicting sequences are withheld. Identical sequences
under different protein IDs retain their biological identifiers; duplicate records
for the same ID collapse, retaining every source. Potential fragments are QC flags,
not asserted truncations. Topology sequence equality validates context reuse; CDD
coordinates are checked, but its source FASTA is not independently supplied.
CDD alignment completeness is retained separately from protein/fold completeness.
No hit rows cannot establish a searched absence without a query-completion manifest.

The atlas selects the rules per candidate. Regex occurrences are one-based inclusive,
including overlaps. Integrin tail checks require one TM and an intracellular segment
after it. Distal/proximal order, signal-peptide overlap, catalytic-domain overlap and
the atlas's explicit cortactin NTA window are evaluated. CDD specific, non-specific,
and superfamily hits at E-value <= 1e-5 are retained in separate evidence tiers.
Configured name/accession patterns screen for domains and ordered combinations. They do not
establish complete architectures, binding surfaces, GEF/GAP activity or active ILK.
Non-specific/superfamily matches support broader domain evidence; their presence
never changes them into specific hits or establishes a specific protein identity.
Alternative overlapping profiles count as one domain locus. Ordered architectures
require non-overlapping loci and preserve the selected profiles and raw-hit provenance.
Model coverage is not available in these CDD hit tables; no coverage value is invented.
CDD `Incomplete` describes model alignment completeness, not whole-protein completeness.
Composite kinase signatures are tested in their expected order inside the same
diagnostic domain; individual signatures in different domains cannot satisfy that
check. Missing literal signatures remain inconclusive because variants exist.
DeepLoc compartment overlap is supporting prediction evidence, not proof of spatial
accessibility or physical contact. Sequence-context mapping is a separate component.

Free-text structural/alignment criteria are exported verbatim as outstanding
requirements. In particular, talin force-exposed VBS, specific phosphorylated sites,
kinase functional competence and complete complementary interfaces are not resolved
by these inputs. The implementation does not execute AlphaFold alignments or infer
regulatory state. `execution_summary.json` lists rules without automated screens.
The rule inventory covers all 132 rules in the v2 blueprint. Each run reports which
rules have automated screens and which need a reviewed site or interface.
Five site-specific rules remain unavailable: TLN_CALPAIN_SITE, FAK_PY_SITE, MLC_REG,
PIPK_TALIN_TAIL, SH2_PY_GENERIC. Each requires mapped sites or regulatory evidence
that the supplied inputs do not contain. See `rule_coverage.tsv` for the exact reasons.
Some newly implemented screens resolve only scaffold context (e.g. talin rod or
vinculin fold), explicitly marked `scaffold_context`; these do not satisfy exact
interface requirements. The beta-tail S/T scan counts residues between ordered
NPxY/F and distal NxxY/F anchors, not phosphorylated or aligned regulatory sites.

Scores are the fraction of **evaluated** components that pass, with a separate
evaluated fraction. They are not probabilities. Required contradictions are
Unsupported; wholly missing evidence is Not evaluated; incomplete required evidence
is Provisional. High confidence requires every required component to pass; missing
optional components do not lower this tier. No regex or domain screen can satisfy the atlas's
outstanding structural criteria. Scores and labels do not depend on experimental
availability; no missing-experiment warning fields are emitted.
The prior atlas confidence floors are not used to promote predictions.
Use `--policy policy.json` to configure specific CDD screens, E-value cutoff and
positive `component_weights` (component name to weight; default equal weights).
Weights affect the reported score, never override a failed required check, and never
turn missing evidence into positive evidence. Existing outputs remain immutable.

## Outputs

- `candidates.faa`, `candidate_mapping.tsv`, `sequence_qc.tsv`, missing/ID reports.
- `context.json`, `context_qc.tsv`, `domain_evidence.tsv` with source lines.
- `families/*/motif_detections.tsv` and `context_filtered.tsv`: occurrences and
  partially compatible observations, respectively. No combined motif TSV.
- `families/*/evolutionary_motifs.tsv`: variant aliases, unique loci, region checks,
  alignment support and divergent-site review proposals. No combined evolutionary TSV.
- `evolutionary_observations.json` (internal checkpoint) and `evolutionary_summary.json`.
- `families/*/variant_hits.tsv` and `candidate_variant_scores.tsv` record the individual
  hit scores and the maximum score for each protein and parent rule.
- `edge_variant_evidence.tsv` and `scan_qc.json` record complementary endpoint
  evidence, source claim labels and the coverage of the evolutionary scoring.
- `domain_catalytic_assessment.tsv`, `failed_context.tsv`, `observations.json`.
- `cytoscape_nodes.tsv`, `cytoscape_edges.tsv`: source/target keys, mechanisms,
  endpoint rule evidence, contradictions, unverified requirements and literature.
- `execution_summary.json` and `manifest.json` for coverage and reproducibility.
- `rule_coverage.tsv`: all atlas rules, screen availability, candidate counts,
  status counts and outstanding requirements.
- `validation_report.json`, `interaction_template_review.tsv`, `execution_report.md`:
  source FASTA rechecks, coordinate/contradiction invariants and pair examples.

Pair evidence is assessed from both endpoints. Every expected rule is retained with
its evaluation status and evidence scope. Successful topology is counted as evidence.
`observed_evidence_rule_count` includes partial/scaffold support;
`satisfied_screen_rule_count` excludes scaffold-only and incomplete domain combinations.
Neither count means all molecular-interface requirements have been resolved.

`evaluation_status` explicitly separates:

- `supported`: the configured measurable requirements are satisfied.
- `partial_support`: evidence is observed, with listed outstanding requirements.
- `no_qualifying_match`: an implemented screen ran without a qualifying match.
- `not_evaluated`: the screen or necessary input/coordinate anchor is unavailable.
- `contradicted`: observed evidence fails a required context check.

Pair outputs also record evaluated and unevaluated rule counts. A pair with some
screens run and none passing is labelled `No qualifying match`; remaining unevaluated
rules remain visible. A missing CDD query is not interpreted as a completed negative
search. Absence of a literal motif does not establish absence of functional variants.
`cytoscape_edges.tsv` is also the pair-interface compatibility/evidence table;
`cytoscape_nodes.tsv` is the candidate-level confidence table. Per-family motif files
include occurrence counts, positions, detection methods and reviewed provenance.
The final network stage automatically runs export verification. Verification failure
stops the run with an explicit error; `--resume` can finish an interrupted verification.
Add `--compare-to /path/to/previous/output` to produce a per-pair transition table
and same-cohort report. Comparison verifies exact sequence and endpoint equality;
the previous labels are used only for reporting and never affect evaluation.

## Evolutionary motif context

The v2 library contains 118 candidate patterns across 22 parent rules. The
blueprint includes 132 rules, 98 templates, 5,422 candidate scan targets, 1,673
pairs, and 3,904 endpoint requirements. Its 3,086 protein nodes are eligible
for sequence lookup. Its 56 nonprotein entities remain in the network.
The node registry, prior feature ledger, and pair requirements are exported
with their original metadata.

The run order is prepare → context → canonical scan → evolutionary evaluation →
network → export verification. `--stop-after scan` includes evolutionary evaluation.
Evolutionary evaluation uses the candidate's atlas family/role and orthogroup,
exact protein sequence, region/topology and available CDD domains. Overlapping
regex aliases within a parent feature form one locus; all raw matches remain
traceable. Separate parental features retain their own interpretation, so the
proximal NPxY/F site cannot also satisfy the downstream distal-site rule.

Folded FG-GAP/repeat signatures remain structural-region screens, not independent
linear binding motifs. Alpha GFFxR requires a verified single TM followed by the
cytosolic motif. Its start must be within 40 residues of the TM end under
`deterministic_evolutionary_scoring.alpha_juxtamembrane_max_offset`. Distal beta-tail
motifs require a cytosolic NPxY/F anchor upstream and a spacer of at most 70
residues containing at least one S or T for contextual support. Unresolved
distal spacing keeps the detected pattern available for review. The beta cysteine pattern supports
an EGF-region prescreen. MIDAS, beta EGF cysteine, calcium-loop and broad beta TM
junction hits need site-specific functional support to become eligible. Exploratory
MIDAS patterns also require anchored alignment support. RGD requires extracellular
placement and reviewed ligand accessibility.

Outputs distinguish `NOT_EVALUATED` (sequence/role unavailable),
`NO_QUALIFYING_MATCH` (regex search completed), `CONTRADICTED` (context failed) and
`PRESCREEN_ONLY` (pattern found, remaining evidence unresolved). Conservation is a
separate field: absent alignments mean `NOT_EVALUATED`, never a negative result.
No sequence-pattern match alone establishes a functional site or binding edge.

### Optional existing alignments

Add `--evolutionary-alignments /path/to/alignments.json`. This reads existing
alignments; it does not run MAFFT, infer trees or change orthogroups. Use separate
entries per orthogroup/paralog subgroup. Every aligned member must be an extracted
atlas candidate, with exact species, orthogroup and full-source sequence SHA-256
from `candidate_mapping.tsv`. This version does not load unlisted external members.
Alignment paths are relative to the manifest. One-based inclusive `start_aa` and
`end_aa` are optional for alignments of contiguous regions; omitted means full
protein. Ungapped residues must equal that exact region. Arbitrarily column-trimmed
alignments that delete internal residues are rejected.

```json
{
  "version": "1.0",
  "alignments": [{
    "orthogroup": "OG_EXAMPLE",
    "subgroup": "reviewed_paralog_subgroup",
    "alignment": "alignments/OG_EXAMPLE.faa",
    "members": {
      "protein_A": {"species": "species_A", "sequence_sha256": "FULL_SEQUENCE_SHA256"},
      "protein_B": {"species": "species_B", "sequence_sha256": "FULL_SEQUENCE_SHA256"}
    },
    "anchors": [{
      "parent_rule_id": "ITGB_NPXY_PROX",
      "start_column": 701,
      "end_column": 704,
      "source": "Provenance of the reviewed homologous-site mapping"
    }]
  }]
}
```

Anchor columns are one-based inclusive alignment coordinates. Without an anchor,
matching alignment columns remain `UNANCHORED_ALIGNMENT`. Anchored pattern agreement
requires matches at the same columns in at least two species in the declared
subgroup. Reports retain matched/assessable proteins, species, alignment hashes and
the observed pattern fraction. Gaps or ambiguous B/Z/X/J at a site exclude that
member from the assessable denominator. This describes the supplied alignment;
it does not establish ancestral states, duplication timing or a whole-family
conservation rate. Unrooted trees are not used for ancestry claims.

If a regex is absent but a supplied exact-site anchor maps a divergent sequence
against a pattern-bearing member from another species, compatible sites can appear
in `alignment_rescue_proposals`. These remain review proposals with coordinates and
provenance; they do not become positive motif observations or alter scores. Missing
topology/domain information remains unknown; a failed region check blocks a proposal.

Optional `--evidence` records with `scope: "evolutionary"` can assess
`family_architecture`, `structural_context`, `partner_interface`, `functional_site`
and `accessibility`. They require
`id`, `rule_id`, `status`, `source` and `sequence_sha256` as above. Structural and
interface, functional-site and accessibility reviews also require the exact
`start_aa` and `end_aa` of the hit. Reviews cannot override computed contradictions. A locus becomes
`CONTEXT_AND_ALIGNMENT_SUPPORTED` only when all checks pass and anchored
multi-species support exists. Exploratory metal-site variants have extra requirements
under the v2 score.

### Deterministic scores and claim status

Each hit is scored out of one using the policy weights for the regex (0.20), atlas
role (0.15), region (0.20), architecture (0.20), topology (0.10) and anchored
orthogroup agreement (0.15). The fixed-weight score reports observed support as
a lower bound. The assessed component weight and assessed-normalized support
show how much evidence was available and what fraction of it passed. The alignment component uses the fraction among
assessable members from other species in the same anchored subgroup. An unresolved
or failed gate leaves the hit's `network_score` blank. The raw compatibility
score remains visible. The per-protein parent-rule score takes the maximum across
hits. Alternative patterns and repeated matches never sum.

For reviewed region intervals, add `--regions regions.tsv` with columns
`protein_id`, `region_type`, `start_aa`, `end_aa`, `architecture_supported`,
`topology_supported`, `functional_site_supported` and `accessibility_supported`.
Coordinates are one-based and inclusive. Use `true`, `false` or an empty value for
unknown. Each positive flag applies to a hit within the relevant interval.
An optional `source` column identifies the evidence. Integrin tail junction
reviews can include a `transmembrane` interval to establish its position relative
to the tail. For independently reviewed endpoint rules, add
`--rule-support rule_support.tsv` with `protein_id`, `rule_id`, `status` and an
optional `source`. Supply both TSVs for the exact candidate sequences used by the run.

`edge_variant_evidence.tsv` reports endpoint evidence and pair readiness. To
resolve pair context, supply `--pair-support pair_support.tsv` with
`Edge_ID`, `status` and `evidence_reference`. The applicable endpoint rules
and the explicit review must both support the pair. Historical edge classes and
numerical weights are carried through from the supplied atlas.
An edge defaults to `EVIDENCE_BASED_HYPOTHESIS`. The exception requires an
explicit species-specific status and citation on that individual edge.

Use `--anchored-rescue reviewed_sites.tsv` for supplied alignment or structural
alternatives. The input requires `protein_id`, `rule_id`, `start_aa`, `end_aa`,
`matched_sequence`, `reference_id`, `reference_site`, `alignment_id`,
`evidence_type`, and `rationale`. The script checks the exact sequence span.
Set `evidence_type` to `ALIGNMENT_RESCUED` or `STRUCTURAL_ANALOGUE`.

Use `--discover-aligned-alternatives` with supplied alignments to retain
candidate sites mapped from a context-supported sequence hit. The sequences
must match the inputs, share the curated role, and belong to the same subgroup
when there are multiple copies per species. The hit table distinguishes these
sites from regex hits and retains the aligned identity and chemistry support.
These candidates remain pending functional review.

For a single candidate FASTA or a motif scan without returned context, use
`python -B evolutionary_motif_scanner.py --fasta /path/to/candidates.faa --output /path/to/new/output`.
This entry point uses the same pipeline. Add `--context-dir` when returned files
are available, and `--evolutionary-alignments` for a manifest of reviewed alignments.
Use a fresh output directory when switching to v2.

The JSON library, policy and TSV register are checked for matching variant IDs,
patterns and parent rules. The bundled register is validated automatically with
the default atlas; `--variant-register` provides this check for a custom atlas.
Alignment manifests, their referenced files and the reviewed TSVs join the
SHA-256 resume contract.

Use `--alignments-dir` to inspect existing orthogroup FASTAs named with their
`OG` identifier. Optional `--subgroups` takes a TSV with `protein_id` and
`subgroup` columns. This route reports unanchored comparisons. A reviewed
alignment manifest is required for alignment evidence to contribute to scores.

The synthetic regression suite is retained in the internal development workspace.
It is not included in the public release. Published outputs still include the
runtime verification reports described above.
