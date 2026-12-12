RETRIEVE ORTHOLOGUES FOR A CONTROL PANEL

This optional preparation tool reads human protein accessions and retrieves
database-supported one-to-one orthologues. Each accepted sequence is traceable
to its source accession, target protein and API response. The main validation
workflow uses prepared FASTA and labels and can run separately from this tool.

SETUP AND FIRST RUN

Run from Thesis/integrin_adhesome_analysis/ with Python 3.9 or later, requests,
and network access to the configured server. The example uses the supplied
candidate TSV. Choose a new output directory for your own retrieval.

  python -m pip install requests
  python -B resource_library/build_validation_set/retrieve_orthologues.py \
    --input validation/build_validation_set/candidates.tsv \
    --out runs/orthologue_results

Add --require-high-confidence to require the database high-confidence flag.
Use --species mus_musculus rattus_norvegicus to select a smaller target panel.
Run the same Python entry point with --help to display the available options.

The default panel is mouse, rat, zebrafish, chicken and Xenopus tropicalis in
vertebrates Compara. These defaults do not cover all model organisms. For other
lineages, select a server and Compara dataset containing both source and target
species using --server and --compara.

INPUT AND ACCEPTANCE

The input is a headered TSV containing accession or input_accession. The supplied
candidate table contains 235 source accessions. UniProt mapping is required;
ambiguous mappings are excluded rather than replaced by gene-symbol guesses.

Acceptance requires ortholog_one2one, a unique target gene/protein, confirmed
species, protein-to-transcript-to-gene linkage, and sequence ID/length checks.
The optional high-confidence policy requires is_high_confidence=1; missing flags
fail that additional gate. Gene-level one-to-one orthology does not establish
identical sequence, equivalent isoforms or conserved function.

OUTPUTS

  all_one2one_proteins.fasta  Unique accepted target proteins
  by_species/*.fasta        Sequences grouped by requested species
  by_candidate/*.fasta      Accepted nonhuman sequences per source accession
  source_mapping.tsv        Source accession-to-human-gene mapping audit
  pair_audit.tsv            Every source/species pair, including exclusions
  accepted_manifest.tsv     Accepted records and sequence SHA-256 hashes
  raw_cache/*.json          Successful API responses and retrieval provenance
  run_metadata.json         Input hash, available release information and counts

NO_ORTHOLOGUE_REPORTED means none was reported by the selected dataset; it does
not establish biological absence. Query and validation errors remain separate.
Exit code 2 indicates unresolved errors; accepted partial outputs are retained.
Inspect pair_audit.tsv before interpreting or reusing them.

Existing output directories are rejected. Choose a new --out for a fresh run;
--refresh ignores cached API responses. Generated datasets and internal software
tests are not included public-release outputs.

API documentation:
https://rest.ensembl.org/documentation/info/homology_species_gene_id
https://rest.ensembl.org/documentation/info/xref_external
https://rest.ensembl.org/documentation/info/lookup
https://rest.ensembl.org/documentation/info/sequence_id
