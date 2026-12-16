bin/ -- scripts on PATH (Nextflow adds bin/ automatically). As in Module 3, every
script is invoked as `python3 "$(command -v <script>)"`, which keeps the sibling import
of m4_seq_common.py resolvable and is robust to a bad shebang.

This directory currently holds the SEQUENCE arm of Module 4 only. The structure and
energetics arm (TCRmodel2 / PyRosetta / interface hydrophobicity / STAG-LLM) comes from
the uploaded scripts and is not in here yet.

PROVIDED HERE (inferred -- nothing was uploaded for this arm; replace with your own
if you have them):
  m4_nettcr_predict.py    NetTCR-2.2 wrapper
  m4_pmtnet_predict.py    pMTnet wrapper
  m4_consolidate_seq.py   within-clonotype percentile consolidation of the two arms
  m4_seq_common.py        shared samplesheet / allele / percentile / summary helpers
                          (imported by all three; same role as mod3_common.py)

The root README specifies this arm as "NetTCR-2.2 and pMTnet, consolidated on a common
within-clonotype percentile scale". It names the scale but does not define it, so
m4_consolidate_seq.py's docstring states exactly what was implemented -- read it before
quoting a percentile.

CLIs
  m4_nettcr_predict.py  --pairs <samplesheet> --out <tsv> [--summary <f>]
                        [--repo <NetTCR-2.2 checkout>] [--model-name N] [--model-type pan|peptide|pretrained]
                        [--mode predict|webserver] [--alpha 10] [--python <interp>]
                        [--cdr12-table <v_gene,cdr1,cdr2>] [--train-peptides <f>]
                        [--work-dir D] [--prepared-out <csv>] [--extra "..."] [--dry-run]

  m4_pmtnet_predict.py  --pairs <samplesheet> --out <tsv> [--summary <f>]
                        [--repo <pMTnet checkout>] [--library <pMTnet library dir>]
                        [--python <interp>] [--min-pep-len 8] [--max-pep-len 15]
                        [--check-library-alleles] [--work-dir D] [--prepared-out <csv>]
                        [--extra "..."] [--dry-run]

  m4_consolidate_seq.py --nettcr <tsv>... --pmtnet <tsv>... --out <tsv> [--summary <f>]
                        [--group-col tcr_id] [--min-peptides 3] [--high 75] [--low 25]
                        [--controls <peptides.txt>]
                        (either arm alone is accepted; the other comes out NA)

Samplesheet (the (clonotype, peptide, allele) key)
  CSV or TSV. Required: tcr_id, peptide. Used when present: allele, cdr3a, cdr3b,
  cdr1a, cdr2a, cdr1b, cdr2b, v_alpha, v_beta, label. Column names are matched
  case-insensitively with aliases (cdr3_beta, CDR3b, B3, hla, ... all resolve), so an
  existing table should slot in unedited. A worked example is in
  tests/fixtures/pairs.csv.
  >>> INFERRED: master.csv / labels.csv were not uploaded, so the schema is read off
  generate_complete_sequences.py and the 31 inlined calls in run_all_models.sh.

Every script writes a `.summary` next to its output (or at --summary), in the Module 3
format: "<TOOL> [script=<name>]: N rows | <key=value ...>". A Nextflow process only has
to publish it; tests can assert on its text. --dry-run (the predictors) builds and
validates the tool's input, writes it, and calls nothing -- the Module 3 dry-run idiom,
and the thing to run first on a new samplesheet.

External tools NOT vendored here and NOT pinned (same as the rest of the repo):
  NetTCR-2.2   github.com/mnielLab/NetTCR-2.2   needs its own TF/keras env + trained models
  pMTnet       github.com/tianshilu/pMTnet      needs its own env + the downloaded `library`
Both are passed in by path (--repo/--library) and run with --python, so each can live in
its own environment without this module depending on either.

Interface assumptions, all marked in the source (`# NETTCR IFACE`, `# PMTNET IFACE`,
`# GUESS`) and worth checking against your checkouts before the first real run:
  * NetTCR input columns are peptide,A1,A2,A3,B1,B2,B3 and its output is
    <outdir>/<model_name>_prediction.csv with a `prediction` column. Other plausible
    score-column names are accepted; an unrecognised one is an error, never a silent NaN.
  * pMTnet input columns are CDR3,Antigen,HLA (CDR3 BETA only -- pMTnet takes no alpha
    chain) and its rank is a percentile against 10,000 random TCRs, LOWER = stronger.
    Its output filename is undocumented, so the wrapper takes the CSV the run created
    and falls back to the -output_log.
  * Both wrappers run the tool with cwd set to its checkout, since both resolve models
    by relative path.
  * --max-pep-len 15 for pMTnet is the class-I bound used elsewhere in the pipeline, not
    a documented pMTnet limit.

Deliberate choices, so they are not "fixed" by accident:
  * Rows are never dropped. An ineligible row (class-II allele for pMTnet, missing CDR3b,
    out-of-range length) stays in the output with pmtnet_eligible=0 and a reason; a
    missing score stays NA and never becomes 0.
  * pMTnet's rank is inverted into pmtnet_score = 1 - rank so both arms are ranked on
    "higher = more reactive". Without that the common percentile scale is meaningless.
  * A clonotype with fewer than --min-peptides scored peptides gets NO percentile. A
    percentile over one or two peptides reads as a strong call and carries no information.
  * The consolidation emits per-arm percentiles plus an agreement label and does NOT emit
    a reactive/not-reactive call, because the root README says this module reports per-arm
    evidence and does not collapse it ("a flag, not a verdict").
  * nettcr_peptide_in_training carries the README's stated limitation into the table: the
    predictors are inconclusive outside their training distribution, which is where the
    non-canonical candidates sit.

Open questions for Ashwin (these change the output, so they are flagged rather than guessed):
  1. CDR1/CDR2: NetTCR-2.2's pan model wants all six loops, but the uploaded Module 4
     code only ever carries CDR3b. Should the module derive CDR1/2 from the V gene (an
     IMGT table in assets/, which is what --cdr12-table expects, and what stitchr.sh
     already implies), or will the samplesheet carry them?
  2. Which NetTCR model: the pan model, a peptide-specific model, or the webserver script
     with TCRbase scaling (--mode webserver)? The default here is the pan model.
  3. Is --min-peptides 3 the right floor for a within-clonotype percentile, given
     run_all_models.sh ran ~31 (clonotype x peptide) combinations in total?
  4. Should the percentile be computed within tcr_id alone (the default) or within
     (tcr_id, allele), when one clonotype is tested against peptides on different alleles?
