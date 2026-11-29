# Evolutionary motif extension — integration report

The operational instructions, input manifest schema and output interpretation are
now merged into the [main README](README.md#evolutionary-motif-context). This file
retains the supplied extension's pattern provenance and scientific scope.

## Scope and preservation

This is an **additive extension** to the two attached JSON resources. It preserves all **81 original motif feature rules**, **36 original interaction templates**, **452 candidate scan targets**, **234 pair expectations**, and **659 pair-endpoint requirements**. It preserves all original regex prescreens, template links, observations, domain policies and score weights. No protein identity or reviewed family annotation is changed.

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
- `schistosoma_evolutionary_motif_variants.tsv`: standalone tabular pattern register; source regexes retained verbatim.

## Biological caveats

1. Long integrin alpha ectodomain / FG-GAP patterns are **folded region signatures**, not independent short linear interaction motifs. Validate seven-bladed beta-propeller organization by domain profiles and structural alignment.
2. Alpha-integrin GFFxR variants need an intact single transmembrane receptor and placement in the immediate **cytosolic** juxtamembrane tail. Generic GFFxR matching alone cannot prove alpha/beta pairing.
3. The DXSXT beta-I MIDAS pattern is retained as an **exploratory variant**; do not equate its function to canonical DXSXS without metal-site aligned structural evidence.
4. Beta-tail NPxY/F matches must be distinguished from distal NxxY/F motifs by **ordering and topology**; regex aliases at the same locus are not independent supporting evidence.
5. Cysteine patterns in beta-EGF domains and short RGD matches are background-prone; require corresponding extracellular/domain architecture and accessibility.
6. Evolutionary conservation and variant identity must be evaluated per orthogroup/paralog subgroup using protein sequences and alignment context. Existing family-level unrooted trees cannot infer duplication timing.
7. No evidence class or weight is automatically upgraded merely because a regex variant matches. The original network confidence system is not modified.

## Implementation note

`run.py` now loads the evolutionary atlas by default and calls `evolutionary.py`
after the canonical scan. The evaluator validates the JSON/TSV/policy mappings,
groups overlapping aliases, checks sequence-region context and optionally compares
mapped sites in supplied orthogroup/subgroup alignments. Outputs are split by
family. Divergent aligned sites remain review proposals. Canonical observations,
protein identities, template links and node/edge scores are preserved. Old sealed
runs require a new output directory under this updated code.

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
