# Candidate-specific functional motif evidence

This module was developed to interpret functional motifs in the context of each
candidate protein. A sequence pattern becomes informative when its domain,
sequence-region and compartment requirements are compatible with the proposed
function. The outputs retain that supporting evidence and any unresolved criteria.

This independent workflow requires Python 3.10+ and the standard library. The bundled
evolutionary atlas is now the default. Supply family FASTAs and existing DeepTMHMM 3line,
DeepLoc CSV, SignalP text and NCBI Batch CD-Search hitdata. The module reuses those
results without rerunning prediction tools. It assesses the atlas's proposed
interactions; it does not establish physical interactions from motif matches alone.

## Run the workflow

From this directory:

```bash
python -B run.py \
  --fasta-dir /path/to/target/handoff/families \
  --context-dir /path/to/annotation_motifs_context/context \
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
All 81 atlas rules are covered by the rule inventory, including rules with no current
candidates. Version 1.2 retains the automated sequence/domain/region screens for 76.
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

The merged library contains 37 candidate patterns mapped to eight existing rules:
34 supplied patterns and three exploratory consensuses. It retains the original
81 rules, 36 interaction templates, 452 scan targets, 234 proposed pairs and 659
endpoint requirements. See the [extension record](evolutionary_motif_integration_README.md)
for resource provenance. Patterns in the library are hypotheses, not observations.

The run order is prepare → context → canonical scan → evolutionary evaluation →
network → export verification. `--stop-after scan` includes evolutionary evaluation.
Evolutionary evaluation uses the candidate's atlas family/role and orthogroup,
exact protein sequence, region/topology and available CDD domains. Overlapping
regex aliases within a parent feature form one locus; all raw matches remain
traceable. Separate parental features retain their own interpretation, so the
proximal NPxY/F site cannot also satisfy the downstream distal-site rule.

Folded FG-GAP/repeat signatures remain structural-region screens, not independent
linear binding motifs. Alpha GFFxR requires a verified single TM followed by the
cytosolic motif; its start must be within 20 residues of the TM end (configurable
as `evolutionary_runtime.alpha_juxtamembrane_max_offset`). Beta-tail motifs require
cytosolic placement and proximal/distal order. The beta cysteine pattern supports
an EGF-region prescreen, not beta-I identity. DXSXT remains exploratory and cannot
become scoring-eligible through these sequence checks. RGD requires extracellular
placement and secretory evidence; complete ligand accessibility remains unresolved.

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
`family_architecture`, `structural_context` and `partner_interface`. They require
`id`, `rule_id`, `status`, `source` and `sequence_sha256` as above. Structural and
interface reviews also require the exact exported `start_aa` and `end_aa` of the
locus. Reviews cannot override computed contradictions. A locus becomes
`CONTEXT_AND_ALIGNMENT_SUPPORTED` only when all checks pass and anchored
multi-species support exists; exploratory metal-site variants remain excluded.

`scoring_eligible` describes eligibility for review, not an applied score increase.
This integration preserves all canonical observations, node/edge confidence rules
and weights. Node and edge tables link evolutionary locus IDs but retain
`evolutionary_score_application: none_additive_review`. The execution report now
summarizes this additional evidence separately. No experimental-availability
warnings or automatic identity changes are introduced.

The JSON library, policy and TSV register are checked for matching variant IDs,
patterns and parent rules. The bundled register is validated automatically with
the default atlas; `--variant-register` provides this check for a custom atlas.
Alignment manifests and their referenced files join the SHA-256 resume contract.

The synthetic regression suite is retained in the internal development workspace.
It is not included in the public release. Published outputs still include the
runtime verification reports described above.
