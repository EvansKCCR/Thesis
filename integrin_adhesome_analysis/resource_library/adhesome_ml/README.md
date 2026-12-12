# Standalone adhesome protein-family classifier

Predict adhesome membership and provisional family identity from protein sequences, either from raw FASTA or with saved Stage 1 evidence. This is a separate tool from the main audit. Model schema `5.8` is recorded in each model manifest.

## Requirements and inputs

Run commands from `Thesis/integrin_adhesome_analysis` using the [main environment](../../config/environment.yml). Training requires a completed labelled calibration branch. For independent evaluation, supply the matching validation branch and its own labels. Raw FASTA prediction also uses HMMER, BLAST+ and a frozen calibration feature package.

The classifier uses Pfam, CDD domain sequence similarity, motifs, domain arrangement and copy number, directional homology, and sequence-derived family-rule signatures. Calibration fits the membership model and probability mapping. Validation records and validation CDD fragments are reserved for evaluation.

## Train and evaluate

~~~bash
python -B resource_library/adhesome_ml/classifier.py train \
  --calibration runs/evaluation/calibration \
  --validation runs/evaluation/validation \
  --out runs/adhesome_model/model --jobs 4
~~~

Training writes a new model directory and generates an internal validation report when a validation branch is supplied. Add `--baseline-validation-predictions PATH` to compare with predictions from an earlier model on the same cohort.

Evaluate a saved model without fitting again:

~~~bash
python -B resource_library/adhesome_ml/classifier.py evaluate \
  --model runs/adhesome_model/model \
  --validation runs/evaluation/validation \
  --out runs/adhesome_model/validation_review
~~~

Review membership metrics separately from exact- and broad-family results. Review `raw_vote_family_threshold_sensitivity.tsv` and the report's threshold grid when comparing family call policies. Family calls use the default 0.30 top raw vote and 0.30 minimum margin with evidence gates. The CLI options `--family-vote-fraction-cutoff` and `--family-vote-margin` let you declare another setting. A changed threshold is a separate evaluation policy. A raw vote fraction measures forest support and is distinct from a calibrated membership probability.

## Predict from raw FASTA

Package the contextual resources using the calibration branch used for training:

~~~bash
python -B resource_library/adhesome_ml/classifier.py prepare-raw \
  --model runs/adhesome_model/model \
  --calibration runs/evaluation/calibration \
  --out runs/adhesome_model/contextual_evidence
~~~

The package includes calibration-derived features, relevant Pfam and motif definitions, directional homology references, CDD fragments and checksum metadata. It can be reused for predictions with the matching model.

~~~bash
python -B resource_library/adhesome_ml/classifier.py predict \
  --model runs/adhesome_model/model \
  --fasta /path/to/unknown_proteins.faa \
  --raw-features runs/adhesome_model/contextual_evidence \
  --out runs/raw_prediction/predictions.tsv --threads 4
~~~

Use `--batch` to process more than 250 proteins in sequential batches. Prediction writes the per-protein TSV, run summary and threshold sensitivity output, retaining queries with missing or weak evidence. Core family hypotheses can remain broad or unresolved when sequence evidence cannot distinguish them.

For a FASTA from a saved Stage 1 handoff, pass `--evidence-dir PATH` pointing to its matching evidence collection instead of `--raw-features`. See `classifier.py predict --help` for batch, threading and family similarity profile options.

The [CDD library guide](cdd_domain_library_v1/README.md) describes fragment provenance. The [main workflow guide](../../docs/WORKFLOW.md#run-calibration-and-validation) describes how to generate the labelled branch inputs.
