# Integrated cancer vaccine discovery pipeline

A modular Nextflow (DSL2) pipeline that takes nucleotide evidence through to ranked,
evidence-backed vaccine candidates. Each module runs standalone or in sequence, on HPC
(Slurm) or AWS, and ships with an `nf-test` suite.

> Status: Modules 1–3 are released. Modules 4–5 are in development (see Roadmap).

## Purpose

Non-canonical antigens from ncRNAs, ncORFs, introns, ERVs, UTRs, aberrant splicing and
fusions are not in the reference proteome, so a standard tryptic search will never see
them. Finding them means widening the candidate space, then controlling the
error rate that widening introduces, and ranking what survives by evidence rather than by
a single predictor's score.

## Modules

### Module 1 — Translation

Turns nucleotide evidence into an origin-annotated protein FASTA that seeds the Module 2
search database.

- **Input modes:** nucleotide FASTA; FASTQ plus metadata; VCF plus reference genome
  (reference-window + ALT reconstruction). Read-aware variant and FASTQ-only alignment
  arms are scaffolded.
- **Rules-based translation:** the reading frames, strand and genetic code come from the
  record's origin class, set in two editable tables (`assets/translation_rules.tsv`,
  `assets/origin_patterns.tsv`). Variants, fusions, aberrant splicing and viral sequences
  get 3 frames; ncRNA, ncORF, intronic, intergenic, ERV and out-of-frame get 6; microbial
  uses genetic code 11. Adding an origin class means adding a row, not editing code.
- **Output:** peptide FASTA and TSV, each record carrying its provenance, plus optional
  IGV-style or Gviz panels.

### Module 2 — MS/MS validation

Tests the translated candidates against immunopeptidomics evidence.

- Fetches data from PRIDE, converts raw files to mzML and streams them via S3.
- Builds a search FASTA in which candidate sequences are tagged `CANON` or `NONCANON` and
  concatenated to the reference proteome.
- Searches with **Sage**, rescores with **MS²Rescore**.
- **Group-specific FDR:** non-canonical candidates have a far worse true-to-false prior
  than canonical ones, so a single global 1% threshold quietly lets false non-canonical
  identifications through. Target–decoy q-values are therefore estimated separately within
  each group, following the NewAnce principle. The success criterion is recovery of known
  presented peptides at the chosen threshold, not raw PSM counts.

### Module 3 — MHC binding

Predicts presentation for the validated peptides with **MHCflurry** and **MHCnuggets**
(class I and II arms), then reconciles them: each peptide is tagged by agreement and
confidence tier rather than by one tool's call. Outputs per-allele agreement statistics,
concordance and count plots, and SHAP-based explanations of individual predictions.

### Module 4 — TCR reactivity (in development)

Two independent arms, deliberately kept separate:

- **Sequence:** NetTCR-2.2 and pMTnet, consolidated on a common within-clonotype
  percentile scale.
- **Structure and energetics:** TCRmodel2 builds the pMHC–TCR interface from the CDR3α/β,
  TCRα/β and MHC sequences; TCRen computes interface ΔΔG and packing; interface
  hydrophobicity is mapped per contact; STAG-LLM scores reactivity from the predicted
  structures. Model confidence is reported as pLDDT.

**Known limitation, by design of the evidence rather than the code:** both sequence
predictors separate well-characterised epitopes (for example the influenza control) from
negatives, but are inconclusive for non-canonical peptides, which lie outside their
training distributions. The module therefore reports per-arm evidence and does not
collapse it into a single call. Treat its output as a flag, not a verdict.

### Module 5 — Immunogenicity

Combines, per peptide:

- distance to the reviewed human proteome (UniProt, no TrEMBL);
- presence in and distance to the HLA Ligand Atlas (healthy-tissue presentation);
- foreignness against IEDB pathogen epitopes;
- anchor-aware similarity, so that TCR-facing mismatches are weighted separately from
  anchor positions;
- PRIME immunogenicity percentile.

Output is a calibrated log-likelihood ratio: a logistic model fitted on per-allele IEDB
positive and negative sets, with the background base rate removed, so the score states how
far the evidence shifts the odds rather than giving an absolute probability. Calibration
sets are small, so the ratios are evidence weights, not probabilities to quote.

Two calibration arms, selected with `--calibration` and mutually exclusive per run: `iedb`
(single calibrated allele, hard gates on exact-self and Atlas matches, abstains off the
allele) and `tesla` (TESLA's validated neoepitopes, multi-allelic, cross-validated grouped
by patient). PRIME and antigen.garnish are not wrapped by the module — their outputs are
supplied as inputs; see `Module_5/module5/assets/README.txt`.

## Installation

Requires Nextflow ≥ 24.04, and `nf-test` for the test suites. External tools (Sage,
MS²Rescore, ThermoRawFileParser, MHCflurry, MHCnuggets) are resolved per process; see each
module's `nextflow.config`.

```bash
git clone https://github.com/akallor/Integrated-cancer-vaccine-discovery-pipeline.git
cd Integrated-cancer-vaccine-discovery-pipeline
```

## Running

```bash
# Module 1 — translate a nucleotide FASTA
nextflow run Module_1/module1/Module_1.nf --fasta 'data/*.fasta' --outdir results/m1

# Module 2 — MS/MS validation, both HLA classes
nextflow run Module_2/module2/Module_2.nf --hla_class both --outdir results/m2

# Module 3 — MHC binding and consensus
nextflow run Module_3/module3_mhcflurry/Module_3.nf --peptides results/m2/peptides.tsv

# Module 5 — immunogenicity, IEDB-calibrated log-odds
nextflow run Module_5/module5/Module_5.nf --calibration iedb \
  --peptides 'results/m3/predictions/pred_*.tsv' --proteome uniprot_human_reviewed.fasta \
  --atlas hla_ligand_atlas.tsv --panel_mhc panel_mhcflurry.tsv \
  --panel_prime prime_res.txt --bg_mhc 'mhcflurry_bg_*.tsv' --bg_prime prime_res.txt \
  --iedb tcell_table_export.tsv --allele 'HLA-A*11:01' --outdir results/m5
```

Each module's `assets/` holds its configuration; place inputs there or override on the
command line.

## Tests

```bash
nf-test test                                  # all modules
nf-test test Module_2/module2/tests/GROUP_FDR.nf.test
```

Three tiers:

1. **Unit, real execution** — the FASTA builder and the group-FDR step run for real on
   small fixtures, covering the dedup-provenance and length-window regressions.
2. **Process contract, stubbed** — IO contracts, per-class tuple shapes and summary
   emission, without the external tools or AWS.
3. **End-to-end, stubbed** — the full DAG for each module.

Fixtures live in each module's `tests/fixtures/`, so the stub tiers are self-contained.
