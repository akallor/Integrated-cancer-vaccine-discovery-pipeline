Inputs (pass on the CLI):

  --peptides      glob or file (1..N) of candidate peptides (one per line, or a table with
                  a 'peptide' column -- e.g. Module 3's pred_*.tsv). Fans out to one
                  distance-scan task per file; the tables are concatenated before the gates.
  --proteome      reviewed human proteome FASTA (UniProt reference, NO TrEMBL). The scan is
                  exhaustive over every same-length window, so an unreviewed proteome adds
                  predicted entries that make "nearest self" meaningless.
  --atlas         HLA Ligand Atlas release TSV (healthy-tissue presentation), or
  --fetch_atlas   download it instead (--atlas_release, default 2020.12). Mutually exclusive
                  with --atlas. Cached in <outdir>/reference via storeDir.
  --group_fdr     Module 2 group_fdr_recovery.tsv. Optional; without it there is no q-value
                  gate (the minimum q per peptide), and candidates are gated on the
                  self/Atlas flags alone.

  --panel_mhc     MHCflurry presentation table for the candidates, or
  --panel_alleles peptide/allele table to predict it from (PREDICT_MHCFLURRY). Mutually
                  exclusive. Prediction is per single-allele genotype, never best-of-N.

  IEDB arm (--calibration iedb, the default):
  --bg_mhc        background MHCflurry table(s), glob or file (1..N)
  --bg_prime      background PRIME output
  --iedb          IEDB T-cell assay export (supplies the labels)
  --panel_prime   PRIME output covering the candidate panel
  --allele        the single allele the fit is calibrated on, e.g. 'HLA-A*11:01'. The score
                  abstains (LLR = 0) for candidates restricted by any other allele.
  --mhc_col       MHCflurry column to fit on; must name the SAME column in the background
                  and panel tables (checked before any task runs).

  TESLA arm (--calibration tesla):
  --tesla         TESLA validated-neoepitope table (mmc4.xlsx or TSV)
  --prime         PRIME output covering the TESLA peptides
  --allele        REJECTED on this arm: it is multi-allelic by construction.

  Figures (optional):
  --positives     file(s) listing validated positive peptides, one sequence per line.
                  plot_PRIME_heatmap.py itself takes sequences on the command line; the
                  process expands the file(s) for it.
  --restriction_map  peptide -> restricting allele, so the heatmap ranks on the actual
                  allele rather than %Rank_bestAllele (a best-of-N artefact). The allele
                  must be spelled the way PRIME names its columns -- A*11:01, not
                  HLA-A*11:01, since only * and : are stripped when matching
                  %Rank_A1101. The process drops a leading HLA- for you.
  --prime_table   PRIME table for the heatmap; defaults to --prime or --panel_prime
  --foreignness_table  ranked table carrying antigen.garnish foreignness + dissimilarity
  --atlas_hits    peptides FOUND in the Atlas (default: none found)

NOT COMPUTED HERE. PRIME, and antigen.garnish foreignness/dissimilarity, have no uploaded
wrapper, so their outputs are supplied as files. set_antigen_garnish.sh (kept here, as
uploaded) installs only the ~2 GB reference directory; the R call that produces the two
columns is missing, so PLOT_SUMMARY_HEATMAPS runs only when --foreignness_table is given.

REFERENCE DATA is not vendored in git -- the proteome FASTA, the Atlas release, the IEDB
export, TESLA mmc4.xlsx and the MHCflurry models are all parameters, each checked with
checkIfExists. Place them here and override on the command line.

NO_GROUP_FDR / NO_GATES / NO_RESTRICTION_MAP / NO_ATLAS_HITS are empty sentinels used to
represent "optional input not given"; the shell blocks test
`[ "!{group_fdr}" != "NO_GROUP_FDR" ]`. Distinct names per process avoid a staged-filename
collision. Do not remove.

The uploaded example invocations are kept here for reference: run_distance_measures.sh,
run_joint_calibration.sh (the canonical argument set: --mhc-col presentation_percentile
--allele "HLA-A*11:01"), run_tesla_calibration.sh, set_antigen_garnish.sh.
