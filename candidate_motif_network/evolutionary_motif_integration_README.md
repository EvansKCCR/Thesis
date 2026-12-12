# Evolutionary motif library provenance

For current commands, the input manifest and output interpretation, see the [candidate motif network guide](README.md#evolutionary-motif-context).

The bundled v2 blueprint incorporates reviewed evolutionary alternatives and supports an optional alignment-based review. The entries below describe the original 37-pattern extension and its biological scope. Use the active registry and the run manifest for the patterns evaluated in a current run.

## Scope and preservation

The original extension added patterns to a blueprint containing 81 motif rules, 36 interaction templates, 452 candidates, 234 proposed pairs and 659 endpoint requirements. It carried forward the existing prescreens, template links, evidence, domain policies and weights.

## Added patterns

- **34** user-supplied candidate region/motif regexes copied verbatim.
- **3** derived exploratory screening consensuses: alpha-integrin `GFF.R`, beta-integrin distal `N..[YF]`, beta-I MIDAS `D.S.[ST]`.
- **37** total integrated entries, mapped to **8** pre-existing feature rules.
- Source observations remain `NOT_EVALUATED_ON_PROTEIN_FASTA` and conservation remains `NOT_VALIDATED_AGAINST_ORTHOGROUP_ALIGNMENTS`.

### Counts by signature class

- `alpha_tail_consensus`: 1
- `alpha_tm_tail`: 4
- `beta_egf_cys`: 1
- `beta_membrane_prox`: 1
- `beta_midas`: 1
- `beta_midas_variant`: 2
- `beta_tail_dist`: 1
- `beta_tail_prox`: 2
- `ectodomain_region`: 13
- `propeller_blade`: 7
- `propeller_ca_block`: 3
- `rgd_ligand`: 1

## Integration locations

- `schistosoma_adhesome_motif_pipeline_spec_evolutionary.json`: adds `evolutionary_motif_library`, `evolutionary_motif_policy`, and `evolutionary_variant_ids` on applicable existing rules.
- `policy.json`: adds `evolutionary_variation_policy`, runtime region settings and rule-specific `evolutionary_variant_ids` while preserving original scoring/evaluator settings.
- [Shared evolutionary motif register](../integrin_adhesome_analysis/config/motif_annotation/schistosoma_evolutionary_motif_variants.tsv). The main motif workflow and the standalone network read the same reviewed patterns.

## Biological caveats

1. Long integrin alpha ectodomain / FG-GAP patterns are **folded region signatures**, not independent short linear interaction motifs. Validate seven-bladed beta-propeller organization by domain profiles and structural alignment.
2. Alpha-integrin GFFxR variants need an intact single transmembrane receptor and placement in the immediate **cytosolic** juxtamembrane tail. Generic GFFxR matching alone cannot prove alpha/beta pairing.
3. The DXSXT beta-I MIDAS pattern is retained as an **exploratory variant**; do not equate its function to canonical DXSXS without metal-site aligned structural evidence.
4. Beta-tail NPxY/F matches must be distinguished from distal NxxY/F motifs by **ordering and topology**; regex aliases at the same locus are not independent supporting evidence.
5. Cysteine patterns in beta-EGF domains and short RGD matches are background-prone; require corresponding extracellular/domain architecture and accessibility.
6. Evolutionary conservation and variant identity must be evaluated per orthogroup/paralog subgroup using protein sequences and alignment context. Existing family-level unrooted trees cannot infer duplication timing.
7. No evidence class or weight is automatically upgraded merely because a regex variant matches. The original network confidence system is not modified.

## Implementation note

`run.py` loads the evolutionary atlas by default. After the canonical scan it
calls `evolutionary.py` for locus and alignment evidence, then
`evolutionary_motif_scanner.py` for v1.3 deterministic scoring. The two entry
points use the same evaluator. The scored tables use one maximum per protein and
parent rule, and interface scores require support on both sides. Atlas claim
labels and citations travel with the pair evidence. Use a new output directory
for a v1.3 run.

## References

- ELM 2022 (motif evolution, biological-context filtering): https://doi.org/10.1093/nar/gkab975
- Integrin alpha beta-propeller architecture: https://pmc.ncbi.nlm.nih.gov/articles/PMC19237/
- Integrin tail evolution and GFFxR: https://pmc.ncbi.nlm.nih.gov/articles/PMC2890464/
- Integrin beta cytoplasmic-tail biology: https://pmc.ncbi.nlm.nih.gov/articles/PMC3985435/
- Integrin beta-I MIDAS structural context: https://pmc.ncbi.nlm.nih.gov/articles/PMC6889490/
- PairK on motif alignments and uncertainty: https://pmc.ncbi.nlm.nih.gov/articles/PMC11291154/

## Validation completed

- Both updated files parse as JSON.
- Every evolutionary regex compiles in Python `re`.
- Every variant references an existing feature rule.
- All original motif rules, templates, candidate targets, pair expectations, site requirements and scoring settings retained.
- Synthetic tests exercise region placement, overlapping aliases, CDD-region checks,
  anchored alignment support, source mismatches, divergent-site proposals and resume
  checks. Existing canonical evaluator regressions remain in the local test suite.
- **Not performed:** analysis of user protein/context datasets, new alignments or
  phylogenetic inference. The integration reads supplied alignments and does not
  claim biological validation of these candidate patterns.
