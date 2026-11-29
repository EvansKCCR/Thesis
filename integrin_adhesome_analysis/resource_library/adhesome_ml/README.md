# Standalone adhesome protein-family classifier

This classifier provides an independent sequence-based route for predicting adhesome membership and provisional protein-family assignments. It accepts raw protein FASTA without Stage 1 recruitment. I have retained the distinction between membership and family identity so that strong evidence for adhesome association does not automatically become an exact family call.

## Features and interpretation

The Random Forest models use Pfam domains, motifs, domain order and copy number, directional homology and a calibration-only CDD domain-sequence bank. Measurable family-identity and post hoc rule signatures add evidence for resolving related families. The current model schema is **v5.8**; saved directory names are user-defined and do not establish model compatibility.

Membership uses its separately calibrated probability for the labelled control distribution. Family calls use raw forest votes, margins and sequence-evidence gates; these votes are decision scores, not biological probabilities. Broad or unresolved calls are retained when the evidence cannot distinguish a specific family.

Validation labels and validation-derived CDD references are excluded from fitting. Stage 1 decisions, final audit assignments and reference topology/localization are not transferred to unknown queries.

## Prepare contextual evidence

Run from `integrin_adhesome_analysis/`, using a compatible trained model and the calibration branch used to fit it:

```bash
python -B resource_library/adhesome_ml/classifier.py prepare-raw \
  --model /path/to/model \
  --calibration /path/to/isolated_validation/calibration \
  --out resource_library/adhesome_ml/contextual_evidence
```

Preparation verifies and packages existing evidence; it does not fit a model or run sequence searches. The package contains calibration raw features, motif definitions, model feature names, matching Pfam models, directional homology references, the frozen CDD bank and a checksum manifest. Controls without qualifying hits remain represented.

The generated package and trained model remain local. A fresh clone requires your own compatible model and calibration outputs. Existing packages are not overwritten; use a new directory when changing the model or feature resources.

## Predict from raw FASTA

```bash
python -B resource_library/adhesome_ml/classifier.py predict \
  --model /path/to/model \
  --fasta /path/to/unknown_proteins.faa \
  --raw-features resource_library/adhesome_ml/contextual_evidence \
  --out runs/raw_sequence_prediction/predictions.tsv \
  --threads 4
```

Every sequence is evaluated. The default limit is 250 proteins; add `--batch` for larger inputs in sequential batches of at most 250. HMMER (`hmmpress`, `hmmscan`), BLAST+ (`blastp`) and the main environment's ML dependencies must be available.

Prediction writes a TSV, a summary JSON and a raw-vote threshold sensitivity table. The summary records model and contextual-library hashes. Search progress is printed in the terminal, and temporary search files are removed after use. No-hit queries remain in the output.

For saved Stage 1 evidence, supply `--evidence-dir` instead of `--raw-features`. Training and independent evaluation commands are in the [workflow guide](../../docs/WORKFLOW.md#standalone-machine-learning-family-classifier). The [CDD library guide](cdd_domain_library_v1/README.md) describes fragment provenance and evidence tiers.

Raw-FASTA support is an execution feature, not a measured gain in recall. Evaluate it on withheld sequences before interpreting performance on new proteomes; BLAST E-values can also depend on batch search space.
