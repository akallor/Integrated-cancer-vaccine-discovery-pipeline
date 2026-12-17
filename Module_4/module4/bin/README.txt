bin/ -- scripts on PATH (Nextflow adds bin/ automatically). As in Module 3, every
script is invoked as `python3 "$(command -v <script>)"`, which keeps the sibling import
of m4_seq_common.py resolvable and is robust to a bad shebang.

This directory holds BOTH arms of Module 4. The sequence arm comes first and is
documented immediately below; the structure and energetics arm, which models the controls
the sequence arm selects, is documented from "STRUCTURE AND ENERGETICS ARM" onwards.

WRITTEN HERE (inferred -- no wrapper for either predictor was uploaded; replace with
your own if you have them):
  m4_nettcr_predict.py    NetTCR-2.2 wrapper
  m4_pmtnet_predict.py    pMTnet wrapper
  m4_consolidate_seq.py   within-clonotype percentile consolidation of the two arms
  m4_seq_common.py        shared samplesheet / allele / percentile / summary helpers
                          (imported by all three; same role as mod3_common.py)

The arm's DIAGNOSTICS, by contrast, are Ashwin's own scripts, vendored unmodified --
module_4_concordance.py and module_4_control_diagnostics.py; see "VENDORED FROM ASHWIN'S
OWN ANALYSIS" below.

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

================================================================================
STRUCTURE AND ENERGETICS ARM
================================================================================

Order of the arm, as the project's 29/09/2026 deck states it (slide 11, confirmed by the
summary on slide 18):

  A) TCRmodel2             PDBs of the pMHC-TCR interface from CDR3a/b, TCRa/b and MHC sequences
  B) TCRen                 interface score and packing  <- the scoring step of this arm
  C) Interface hydrophobicity   per-contact hydrophobicity over the CDR3a/b x peptide block
  D) STAG-LLM              TCR reactivity as a logit score from the TCRmodel2 PDBs
  plus PyMOL for visualisation, and pLDDT per PDB as model confidence.

The arm's input is the selection the SEQUENCE arm makes: "taking 2 positive & 2 negative
controls identified in the sequence-based approach". SELECT_CONTROLS does that selection
from m4_consolidate_seq.py's table, so the two arms are chained, not parallel.

A note on what the energetics numbers are, because the README's wording overpromises:
NEITHER tool produces a ddG. PyRosetta's get_interface_dG() is a dG (bound minus separated
chains, in Rosetta Energy Units) and TCRen's output is a statistical-potential ranking score,
not a free energy. A ddG would be the effect of a mutation, which nothing here computes. The
columns are named for what they are.

UPLOADED (real, unmodified):
  run_tcrmodel2.py            TCRmodel2 driver for the full TCR–pMHC complex. absl flags:
                              --output_dir --job_id --tcra_seq --tcrb_seq --pep_seq
                              --mhca_seq [--mhcb_seq] [--relax_structures]
                              [--max_template_date] [--ignore_pdbs_string] --tp_db --ori_db.
                              Writes <output_dir>/<job_id>/ with ranked_{0..4}.pdb,
                              statistics.json (ranking_confidence, plddt, ptm, iptm,
                              tcr-pmhc_iptm, cdr3a/b_plddt, IpLDDT, template names) and
                              tcr_seqs.json. Renumbers chains to A=MHC, C=peptide, D/E=TCRa/b.
  run_tcrmodel2_ub_pmhc.py    same, unbound pMHC only (no TCR).
  run_tcrmodel2_ub_tcr.py     same, unbound TCR only (no pMHC).
  run_alphafold_tcrmodel2.3.py  DeepMind's run_alphafold.py as patched by TCRmodel2
                              (--use_custom_templates, --msa_mode, --gen_feats_only,
                              --substitute_msa, --has_gap_chn_brk, ...). The three drivers
                              subprocess into it; it is not called directly by the pipeline.
  interface_hydrophobicity.py CDR3-focused contact map + interface metrics. Real CLI:
                              <pdb> --mhc-chains --peptide-chains --tcr-chains --cdr3a
                              --cdr3b [--cutoff --hbond-cutoff --saltbridge-cutoff --label
                              --append-metrics --outdir --list-chains]. Writes
                              <stem>_interface_contacts.tsv, <stem>_interface_metrics.tsv,
                              <stem>_interface_full.png, <stem>_cdr3_peptide.png,
                              <stem>_colour_by_hydrophobicity.pml. Needs biopython
                              (PDB + SASA), numpy, pandas, matplotlib.

WRITTEN FOR THE PIPELINE (replacing scripts that could not be processes as uploaded):
  m4_build_samplesheet.py     replaces generate_complete_sequences.py. That script joined
                              master.csv + labels.csv against a hardcoded three-entry
                              TCR_SEQUENCE_DB and a two-allele MHC_SEQUENCE_DB, chose the
                              allele with an inline `A*11:01 if peptide in [...] else
                              A*33:03`, and emitted run_all_models.sh — 31 sequential driver
                              calls. Nextflow replaces the emitted script; the sequence and
                              allele tables become inputs (--tcr-db, --allele-map).
  m4_stitchr_fill.py          replaces stitchr.sh, which held two hand-written
                              `stitchr -v TRAV8-3 -j TRAJ39 -cdr3 ...` calls. Fills
                              tcra_seq/tcrb_seq for every samplesheet row carrying V/J/CDR3.
                              `stitchrdl` must have been run once for the IMGT data; nothing
                              is invented if stitchr is missing — the run fails naming the rows.
  m4_resolve_mhc.py           allele -> MHC sequence from assets/mhc_sequences.tsv. An
                              unresolvable allele is an error, never a fallback to another one.
  m4_relax_score.py           replaces run_pyrosetta.py, per structure. That script had no
                              CLI: base_dir="experiment", an eight-folder hardcoded list and
                              the interface fixed at "DE_CA". Same metrics and column names
                              (Interaction_dG_(REU), BSA, Shape_Complementarity_(Sc),
                              PackStat_Score); --pdb --label --interface --out --relaxed-out.
                              This is INTERFACE QC, not the arm's score, and it is OFF BY
                              DEFAULT (--run_pyrosetta). Interface dG in REU scales with
                              interface size, so it tracks BSA and discriminates cognate from
                              non-cognate pairs weakly; what packing, complementarity and
                              buried area are good for is asking whether a predicted complex
                              is a physically sensible interface at all, which belongs beside
                              pLDDT. Two cautions carried over from the uploaded script:
                              PackStat is stochastic, and one FastRelax trajectory per
                              structure is recorded as if it were deterministic. NEEDS
                              PYROSETTA, which is licensed and so cannot be shipped in a
                              public image -- see the conda profile.
  m4_tcren_score.py           THE SCORING STEP of this arm: wraps TCRen, whose residue-level
                              statistical contact potential is fitted on TCR-pMHC structures
                              and benchmarked on exactly this question (median cognate rank
                              19% leave-one-out, ROC AUC ~0.7). Ranks a clonotype's candidate
                              peptides against one template. The potential matrix is a
                              required param: the package ships several
                              (native141226, released_tcren2, original_tcren, karnaukhov2022)
                              and only the archived original_tcren corresponds to the
                              published benchmark, so leaving it unpinned makes scores
                              incomparable between runs. Installs with `pip install tcren`
                              (CPU, minutes per structure) but is licensed for academic and
                              non-commercial research only.
  m4_select_controls.py       the hand-off from the sequence arm: picks each clonotype's top
                              --n-positive and bottom --n-negative pairs out of
                              m4_consolidate_seq.py's consolidated table and writes the
                              structure arm's samplesheet. The deck's arm takes 2 positive and
                              2 negative controls per clonotype, which are the defaults.
  m4_evidence_plots.py        the structure arm's diagnostic figures, as the deck shows them:
                              per-PDB pLDDT across ranked models (slide 15), TCRen interface
                              score per positive/negative control (slide 16) and the STAG-LLM
                              logit distribution per control pair as violins (slide 17).
  m4_interface_plots.py       the four figures that run_pyrosetta.py drew at the end of its
                              loop, moved to the collected table. Its plot 4 keyed off two
                              hardcoded dicts naming eight complexes and would have drawn an
                              all-NaN panel for any other run; the pairing is now an optional
                              --groups table and the panel is skipped without one.
  m4_stag_logit.py            replaces get_logit_dataframe.py, which hardcoded one run's STAG
                              probabilities (8 groups x 5 ranked models) and logit-transformed
                              them. Same output columns; the probabilities are now an input.
  m4_collect.py               joins statistics.json, the PyRosetta row, the contact metrics,
                              the STAG logits and the samplesheet into
                              module4_structure_evidence.tsv. Per the README the arms are
                              reported side by side, so there is deliberately no combined
                              score column.

VENDORED FROM THE TCRmodel2 CHECKOUT (2026-12-17, supplied by Ashwin -- unmodified)

  scripts/parse_tcr_seq.py        ANARCI parsing: CDR3, variable domain, V/J germlines
  scripts/pdb_utils.py            sequence extraction, chain renaming, MDAnalysis alignment
  scripts/pmhc_templates.py       pMHC template search and the query->template alignment file
  scripts/seq_utils.py            ANARCI/hmmsearch trimming of TCR and MHC sequences
  scripts/tcr_utils.py            AHO renumbering and the chain-order convention
  scripts/parse_tcr_seq_from_json.py      standalone: TCR fields out of a statistics.json
  scripts/parse_cdr_confidence_from_json.py  standalone: per-model CDR3a/CDR3b pLDDT
  scripts/download_alphafold_params.sh    DeepMind's fetcher for --ori_db's params/
  scripts/download_pdb_mmcif.sh           DeepMind's fetcher for --ori_db's pdb_mmcif/
  pmtnet_shap.py                  pMTnet explainability (alanine scan / KernelSHAP)
  interface_hydrophobicity_map.py the whole-interface hydrophobicity map

All three TCRmodel2 drivers do `from scripts import ...` at module level, so this closes
the gap that stopped them importing. Python puts a script's own directory on sys.path, so
bin/scripts is importable with no PYTHONPATH; the modelling processes additionally copy it
into the task directory because seq_utils.trim_mhc opens "./scripts/mhc_hmm/classI.hmm"
relative to the working directory.

interface_hydrophobicity_map.py is the EARLIER, whole-interface version of
interface_hydrophobicity.py, which is the one the pipeline uses: the newer script adds the
CDR3 x peptide submatrix the deck's figures need, and the whole-interface map is mostly
TCR-vs-MHC framework contact that is conserved across essentially every complex. Both are
kept and either can be dispatched with --contacts_script.

VENDORED FROM ASHWIN'S OWN ANALYSIS (2026-12-17 -- unmodified)

  module_4_concordance.py          the script run_module_4_concordance_v2.sh calls
  module_4_control_diagnostics.py  the script run_plot_diagnostics.sh calls

Both replace the m4_concordance.py / m4_control_diagnostics.py written here while only
their wrappers were available; those two are gone and these are what the pipeline runs.

NAMING. The file arrived as module_4_concordance_v2.py, but the diagnostics script does
`from module_4_concordance import cdr3_core, load_nettcr, load_pmtnet, within_group_pct`.
It is vendored under the name that import expects. Nothing inside either file was edited;
bin/ is on PATH and Python puts a script's own directory on sys.path, so the sibling
import resolves with no PYTHONPATH.

WHAT THEY DO, AND WHY THE PIPELINE ADAPTS TO THEM RATHER THAN THE REVERSE. Both read the
PREDICTORS' OWN output shapes -- NetTCR's peptide,A3,B3,prediction and pMTnet's
CDR3,Antigen,HLA,Rank -- not the normalised tables m4_nettcr_predict.py and
m4_pmtnet_predict.py emit. Since they are unmodified, m4_seq_to_raw.py renames the
columns into those shapes before each step. It renames and nothing else: no score is
recomputed and no missing value is filled. pMTnet's Rank is passed through as the tool
reports it (lower = more reactive), because both scripts orient it themselves
(pmtnet_signal = -Rank in one, reactivity = 1 - Rank in the other); flipping it in the
adapter would invert both.

  module_4_concordance.py     harmonises the two tools onto a within-CDR3 reactivity
                              percentile, joining on a CDR3-beta CORE (one leading C and
                              one trailing F/W stripped) so NetTCR's trimmed loops match
                              pMTnet's full CDR3. Reports intra-tool cognate rank and
                              per-TCR AUC, inter-tool Spearman and a reactive-call
                              cross-tab, and a GATED concordance -- Spearman plus Cohen's
                              kappa on only those pairs NetTCR is in-distribution for and
                              pMTnet could legitimately HLA-restrict -- then prints a
                              plain-English verdict. Outputs merged_harmonized.tsv,
                              intra_tool_summary.tsv, inter_tool_summary.tsv,
                              concordance_eligible_subset.tsv, concordance_heatmap.png,
                              reactive_venn.png, per_tcr_rank_dotplot.png.
                              TWO CONTROLS FILES ARE NOT THE SAME FILE: this script's
                              --controls is a COGNATE list (cdr3b, peptide) and it treats
                              EVERY row as a positive. m4_seq_to_raw.py --cognate-out
                              projects the labelled file down to its positives first;
                              passing the labelled file whole would mark its negatives
                              cognate and invert the intra-tool analysis.
  module_4_control_diagnostics.py
                              per-TCR control diagnostics from the RAW scores: a ranking
                              heatmap per (predictor x TCR) with positives starred and
                              negatives ringed, and Bayesian-style ridgelines putting the
                              known label (a Beta peaked at 1 or 0) beside the predictor's
                              posterior, with P(the predictor agrees) printed per row.
                              --scale raw shows calibration, --scale rank is
                              calibration-free, --scale both emits each. Its --controls is
                              the LABELLED file (cdr3b, peptide, label, optionally tcr_id,
                              hla, panel) and is passed through unprojected. It splits
                              TCRs into one figure per panel -- an explicit panel column,
                              else the restricting HLA -- so the canonical A*02:01 flu
                              control gets its own figure instead of being pooled with the
                              non-canonical antigens. A TCR therefore needs ONE panel
                              value; a TCR carrying two keeps only the first.
                              Neither script writes a .summary, so the processes build one
                              from what each produced, lifting the verdict line VERBATIM
                              rather than recomputing it.

  m4_seq_to_raw.py            the rename-only adapter described above, and the cognate
                              projection.
  m4_cat_shards.py            joins per-shard prediction tables into one table per
                              predictor, keeping a single header. Both vendored scripts
                              take ONE file per predictor; a plain `cat` would leave a
                              header in the body for pandas to read as a data row. A shard
                              whose header differs is an error, not a silent misalignment.

Both vendored scripts need SciPy, which nothing else in this module does.

NOT IN THIS REPO — real gaps, and what each one blocks:

  1. The TCRmodel2 data/ tree and the mhc_hmm profiles. pmhc_templates.py reads
     data/templates/nr_cls_{I,II}_complexes.txt and data/templates/pdb/*.pmhc.pdb, and
     parse_tcr_seq.get_seq greps data/databases/pdb_seqres.txt, all by paths relative to
     the working directory; seq_utils.trim_mhc reads scripts/mhc_hmm/*.hmm. The supplied
     folder was .py and .sh only, so these are still external: pass --tcrmodel2_data for
     the data tree and --tcrmodel2_scripts to overlay the HMM profiles. Separately,
     --ori_db (pdb_mmcif + AlphaFold params) and --tp_db (the TCR-pMHC fasta databases)
     are the AlphaFold-side databases; scripts/download_alphafold_params.sh and
     scripts/download_pdb_mmcif.sh fetch them, and both need aria2c.

  2. The STAG-LLM scoring step. The README names STAG-LLM as the structure arm's reactivity
     score, but no scorer was uploaded. check_contacts.sh shows the input is pickled
     hetero-graphs under hetero_edge_graphs/ keyed
     <peptide>_<cdr3a>_<cdr3b> with tcr2pep / tcr2hla edge indices — so the graph BUILDER is
     missing too. get_logit_dataframe.py hardcoded the resulting probabilities.
     SCORE_STAG_LLM therefore assumes only a minimal contract — `<script> --pdb <ranked_N.pdb>...
     --id <job id> --out <tsv with a probability column>` — and runs only when
     --stag_score_script is given. Adjust that process's shell block to the real CLI when the
     scorer arrives. --stag_probabilities feeds probabilities in directly meanwhile.

  3. A TCRen potential matrix. `pip install tcren` brings the package; --tcren_potential
     has no default on purpose, because only the archived original_tcren corresponds to the
     published benchmark and an unpinned matrix makes scores incomparable between runs.

  4. The NetTCR-2.2 and pMTnet checkouts and pMTnet's trained library. Separate projects
     with their own weights, so they are not vendored: pass --nettcr_repo, --pmtnet_repo
     and --pmtnet_library. Without them the predict steps fail naming what is missing.
     PMTNET_SHAP is the one exception: without a pMTnet install it runs --shap_mode demo
     on a transparent stand-in and writes that mode into its summary.

  5. master.csv / labels.csv themselves (the clonotype x peptide design). The only evidence
     of the design is the 31 inlined calls in run_all_models.sh; assets/pairs_example.csv is
     the first three of them, with the CDR3s read back off the variable sequences.

  6. check_contacts.sh is not wrapped. It is ad-hoc QC over $HOME-relative paths (peptide↔TCR
     neighbour counts across ranked_{0..4} and the edge-index shapes of a pickled graph);
     INTERFACE_CONTACTS computes the contact side of it properly, and the graph side needs (2).

NEITHER TCRen NOR PyRosetta PRODUCES A ddG. TCRen gives a residue-level statistical
contact-potential score and PyRosetta an interface energy in Rosetta Energy Units. The
root README's "interface ddG" wording is wrong; the column names here say what the number
actually is.
