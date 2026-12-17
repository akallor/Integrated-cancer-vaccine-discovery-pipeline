# Module_4 test suite (nf-test)

    nf-test test
    nf-test test tests/Module_4.pipeline.nf.test

The arm order these tests encode comes from the Aureon meeting 4 deck (29/09/2026),
slides 11 and 18: the **sequence arm runs first** and `SELECT_CONTROLS` picks the
complexes the structure arm models. Nothing here models a complex the sequence arm
did not rank, unless you hand it `--pairs` directly.

## Tier 1 — unit, REAL execution (no GPU, no AlphaFold, no PyRosetta)
- **SEQ_CONCORDANCE** — runs Ashwin's own `module_4_concordance.py`, vendored
  unmodified, so what the test pins is the ADAPTER around it: two NetTCR shards must join
  into one table with a single header (a stray header read as a data row would poison
  every statistic), the normalised tables must be renamed into the shapes that script
  actually reads, and the LABELLED controls file must be projected to its positives
  before being passed as `--controls`, because that script treats every row there as a
  cognate positive. The test asserts exactly 3 cognate rows out of 11, and that the
  summary carries the script's own verdict verbatim (`Spearman=0.94`), not a recomputed
  one.
- **CONTROL_DIAGNOSTICS** — runs Ashwin's own `module_4_control_diagnostics.py`,
  unmodified. It splits TCRs into one figure per panel, so the canonical A*02:01 flu
  control gets its own figure rather than being pooled with the non-canonical antigens;
  the test asserts both panels for both predictors on both scales (12 figures) and that
  `--controls` reaches it unprojected (9 labelled pairs, 3 positive and 6 negative).
- **PMTNET_SHAP** — with no pMTnet install the step falls back to `--shap_mode demo`; the
  test asserts the summary says `mode=demo`, so a figure drawn without pMTnet can never
  be presented as a pMTnet attribution. A second case asserts that asking for
  `--shap_mode pmtnet` without an install is an error rather than a silent demo.
- **RESOLVE_MHC** — allele -> MHC sequence off the asset table. Pins the 275 aa
  A\*11:01 sequence, the `hla-a*11:01` -> `A*11:01` normalisation, and that an
  explicit `mhca_seq` column wins. A second case asserts `!workflow.success` on an
  allele the table does not carry (`C*07:99`): resolution never falls back.
- **SELECT_CONTROLS** — the sequence-arm hand-off. Pins that a clonotype's top-ranked
  peptides become `positive_control`, its bottom-ranked `negative_control`, that the
  slices cannot overlap on a small panel, that percentile ties land in `middle`, and
  that `--keep_peptides` forces a peptide through as `forced_keep`.
- **INTERFACE_CONTACTS** — `interface_hydrophobicity.py` on a hand-built 3-chain PDB
  fixture. Counts are pinned exactly: 27 contacts, all 27 in the CDR3 x peptide block
  (cdr3a 14, cdr3b 13), 5 peptide residues contacted, 4 H-bonds, BSA 389.5 A^2.
- **LOGIT_TABLE** — STAG probability -> logit. Pins
  `logit = log(0.9971/0.0029) = 5.840140328842314` and that the edge file's 0 and 1 are
  clipped rather than becoming +/-inf.
- **COLLECT_M4** — the join of stats, TCRen, energetics, contacts, STAG and pairs into
  `module4_structure_evidence.tsv`. Asserts the column set, including `selected_as`, and
  that no combined/consensus score column is invented.
- **EVIDENCE_PLOTS** — the deck's three Module 4 figures (pLDDT per model, TCRen score,
  STAG logit violins) plus `fig_evidence_summary.tsv`. Needs matplotlib/seaborn/pandas.
- **INTERFACE_PLOTS** — the four PyRosetta QC panels on a collected table. A second case
  runs it without `--groups` and asserts three figures, not four.

## Tier 2 — contract, stub
- **MODEL_TCRMODEL2** — stub contract: output schema (`<id>/ranked_0.pdb`,
  `<id>_statistics.json`, `<id>.summary`) and the dispatched script name. A second case
  runs the process for real under `--dry_run`, which exercises the samplesheet checks
  (class I peptide 8-15 aa, class II exactly 11, no empty sequences) and writes
  `dry_run.txt` without touching AlphaFold.
- **SCORE_TCREN** — stub contract for the energetics step, and a case asserting
  `!workflow.success` when `--run_tcren` is given without `--tcren_potential`. The real
  scorer refuses to emit a score without a potential rather than guessing one.

## Tier 3 — end-to-end
`Module_4.pipeline.nf.test` covers, in stub unless marked REAL:

- the `--pairs` route (clonotype x peptide x allele straight in),
- the `--consolidated` route (sequence arm -> `SELECT_CONTROLS` -> the structure arm),
- the `--seq_pairs` route, which runs BOTH arms in the deck's order: NetTCR-2.2 and
  pMTnet, consolidation, concordance, control diagnostics and pMTnet attribution, then
  selection and the structure arm,
- the same route without `--controls`, asserting the control panel is absent rather than
  drawn from a guessed label set,
- `-entry SEQ` REAL, the sequence arm alone, asserting the structure arm did not run,
- that `--seq_pairs`, `--consolidated` and `--pairs` are mutually exclusive,
- `--unbound_refs` plus `--stag_probabilities` (14 tasks rather than 12),
- `--dry_run` REAL, where `RESOLVE_MHC` and `COLLECT_M4` execute for real,
- `-entry PLOTS` REAL on an existing evidence table (4 figures with `--groups`),
- `-entry SAMPLESHEET` REAL, building `samplesheet/pairs.csv` from a design CSV,
- four guards, each asserting `!workflow.success`: neither input given, both inputs
  given, `--run_tcren` with no potential, and both STAG modes at once.

## Running without nf-test

nf-test could not be installed in the environment this module was written in —
`code.askimed.com` and `github.com` are unreachable from it and nf-test is not on Maven
Central. **The suite is written but has never been executed by nf-test.** Every
assertion above was instead verified by running the equivalent `nextflow run` invocation
and the scripts directly; Nextflow itself was obtained as
`io/nextflow/nextflow/25.04.4/nextflow-25.04.4-one.jar` from `repo.maven.apache.org` and
run as `java -jar nextflow-one.jar`. Run `nf-test test` once in an environment that can
install it, and expect to adjust snapshot/assertion syntax rather than behaviour.

## Python the tests need

`pandas`, `numpy`, `matplotlib`, `seaborn`, `biopython` and **SciPy** (which only the two
vendored sequence-arm scripts need). The vendored TCRmodel2
`scripts/` package additionally imports `MDAnalysis`, `anarci` and `absl-py`, but no test
exercises it — the modelling processes are stubbed. No NetTCR-2.2 or pMTnet checkout, no
AlphaFold weights, no TCRmodel2 data tree, no PyRosetta, no TCRen potential and no GPU: every process that needs one has a
`stub:` block, and the steps that can do useful work without one
(`MODEL_TCRMODEL2` under `--dry_run`, `INTERFACE_CONTACTS`, `SEQ_CONCORDANCE`,
`CONTROL_DIAGNOSTICS`, `PMTNET_SHAP` in demo mode) are tested for real.

`--dry_run` also reports what the modelling step found: `scripts_pkg=<n> module(s)
vendored`, `mhc_hmm=present|MISSING` and `data_tree=present|MISSING`. That is the fastest
way to check whether `--tcrmodel2_scripts` and `--tcrmodel2_data` are wired correctly
before committing a GPU to a run.
