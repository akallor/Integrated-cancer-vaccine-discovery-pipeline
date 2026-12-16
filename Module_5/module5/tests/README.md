# Module_5 test suite (nf-test)

    nf-test test
    nf-test test tests/Module_5.pipeline.nf.test

## Tier 1 — unit, REAL execution (no MHCflurry, no PRIME, no fitting)
- **SELF_DISTANCE** — the exhaustive BLOSUM62 scan on a 3-protein fixture: one protein
  carries an exact window of `SLLQHLIGLK`, another a single-residue neighbour of
  `KYKDRTNILF`. Pins the exact-self flag and the 90% identity / 1 mismatch call.
- **ATLAS_DISTANCE** — a 4-ligand fixture with three class-I ligands and one 17-mer
  class-II ligand. Asserts both class tracks are scored and that the class-II distance is
  the larger one, i.e. the tracks were not pooled; pins the anchor-only class-I flag.
- **ANCHOR_MISMATCH** — the anchor/TCR-facing split and the HIGH/MEDIUM/LOW tiers. The
  fixture includes a peptide with 4 mismatches of which one is at the P2 anchor, so the
  tier follows the TCR-facing count rather than the total. A second case runs the same
  process on the Atlas table, pinning the nearest-column auto-detection.
- **BUILD_GATES** — the gate table, with two PSM rows per peptide so the "minimum q"
  rule is exercised; a second case asserts that without `--group_fdr` the `q_value`
  column is *absent* rather than silently passing.
- **BUILD_TESLA_SCORES** — the own-allele PRIME column. The fixture makes `%Rank_A1101`,
  `%Rank_B0702` and `%Rank_bestAllele` disagree for every peptide, so the test fails if
  the merge ever falls back to best-of-N.
- **COMBINE_TABLES** — shard concatenation under a single header.
- **PLOT_SELF_DUMBBELL / PLOT_PRIME_HEATMAP / PLOT_SUMMARY_HEATMAPS** — the figures, drawn
  for real. The PRIME heatmap has a case with and without a restriction map (the summary
  text records which ranking was used); the summary-heatmap fixture carries a missing
  foreignness value, because no IEDB alignment is not a foreignness of zero.
  Needs `matplotlib`, `numpy`, `pandas`, `biopython` (BLOSUM62) and `scipy`.

## Tier 2 — contract, stub
- **PREDICT_MHCFLURRY** — a stub contract test (schema carries `allele`, never
  `best_allele`) plus a REAL `--dry_run` that runs the script's own length filter, dedup
  and per-allele grouping up to, but not including, loading the models. Needs pandas only.
- **CALIBRATE_JOINT_LLR**, **CALIBRATE_TESLA** — stubbed deliberately. A real joint fit
  needs a background with ≥ 10 positives and ≥ 10 negatives (the script exits below that),
  and the TESLA arm needs enough patients for GroupKFold; neither belongs in a fixture.
  What is pinned is the output contract: LLR + odds multiplier + gate verdict + abstain
  reason for the IEDB arm, and per-pMHC LLRs + a metrics table reporting PR-AUC beside
  ROC-AUC for the TESLA arm. Add a smoke tier once a real background is available.
- **FETCH_ATLAS** has no real test: it downloads an Atlas release over the network.

## Tier 3 — end-to-end
- Both calibration routes in stub, including the `--panel_alleles` path that predicts the
  panel first, and assertions that each arm leaves the other's outputs absent.
- Three rejections, each with `assert !workflow.success`:
  `--calibration tesla` with `--allele` (that arm is multi-allelic);
  `--mhc_col` missing from the panel table (background and panel must fit the same
  column — caught from the file headers before any task is submitted);
  `--atlas` together with `--fetch_atlas`.
- `PLOTS` entry draws the whole figure arm FOR REAL on an existing distance table.

Fixtures live in `tests/fixtures/` (`stub/`, `distance/`, `gates/`, `calib/`, `plots/`),
so every tier is self-contained. The peptide set is the same three 10-mers throughout:
`KYKDRTNILF` (near-self, anchor-only Atlas match), `SLLQHLIGLK` (exact self match, the
one the gates must exclude) and `GILGFVFTLK` (distant, off-allele).
