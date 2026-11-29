# Candidate-specific functional motif evidence

I developed this module to interpret functional motifs in the context of each
candidate protein. A sequence pattern becomes informative when its domain,
sequence-region and compartment requirements are compatible with the proposed
function. The outputs retain that supporting evidence and any unresolved criteria.

This independent workflow requires Python 3.10+ and the standard library. Supply
the motif atlas specification JSON, family FASTAs and existing DeepTMHMM 3line,
DeepLoc CSV, SignalP text and NCBI Batch CD-Search hitdata. The module reuses those
results without rerunning prediction tools. It assesses the atlas's proposed
interactions; it does not establish physical interactions from motif matches alone.

## Run the workflow

From this directory:

```bash
python -B run.py --atlas /path/to/schistosoma_adhesome_motif_pipeline_spec.json \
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
candidates. Version 1.1 supplies automated sequence/domain/region screens for 76.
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

The synthetic regression suite is retained in the internal development workspace.
It is not included in the public release. Published outputs still include the
runtime verification reports described above.
