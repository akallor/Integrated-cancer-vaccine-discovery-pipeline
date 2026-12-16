#!/usr/bin/env python3
"""Module 4, sequence arm -- consolidate NetTCR-2.2 and pMTnet on a common
within-clonotype percentile scale.

This is the "consolidated on a common within-clonotype percentile scale" step the root
README specifies for Module 4's sequence arm. No consolidation script was uploaded, so
the scale is defined here -- read this docstring before trusting the numbers.

>>> INFERRED <<< the README names the scale but not its construction.

What the scale is
  For each clonotype, that clonotype's peptides are ranked against one another,
  separately per arm, and the rank is expressed as a percentile from 0 to 100 where
  100 is that clonotype's most reactive-looking peptide.

Why within clonotype
  NetTCR returns a model probability and pMTnet a percentile against 10,000 random
  TCRs. Neither is calibrated across TCRs: one clonotype can sit high or low in both
  tools for reasons that have nothing to do with the peptide being compared. Ranking
  inside the clonotype removes that per-TCR offset, which is what makes a NetTCR number
  and a pMTnet number comparable at all. Direction is normalised first: both arms are
  ranked on a "higher = more reactive" score (pMTnet's rank is inverted upstream into
  pmtnet_score = 1 - rank).

What it is not
  It is not a probability, and it is not comparable between clonotypes with different
  peptide panels: a peptide at the 100th percentile is only the best of what that
  clonotype was tested against. A clonotype with fewer than --min-peptides scored
  peptides gets no percentile at all (NaN, flagged), because a percentile over one or
  two points reads as a strong call while carrying no information.

  Per the README, the arms are reported side by side and are NOT collapsed into a
  reactive / not-reactive call. `seq_percentile_mean` is a convenience ordering, and
  `seq_arm_agreement` says whether the arms agree; neither is a verdict. Treat the
  output as a flag.

Usage
  m4_consolidate_seq.py --nettcr nettcr_*.tsv --pmtnet pmtnet_*.tsv \
      --out seq_consolidated.tsv [--controls assets/positive_controls.txt]
  m4_consolidate_seq.py --nettcr nettcr_a.tsv --out seq_consolidated.tsv   # one arm

Output columns
  pair_id tcr_id peptide allele cdr3a cdr3b
  nettcr_score nettcr_percentile nettcr_basis_n
  pmtnet_rank pmtnet_score pmtnet_percentile pmtnet_basis_n
  seq_percentile_mean      mean of the per-arm percentiles that exist (NaN if none)
  seq_percentile_delta     |nettcr_percentile - pmtnet_percentile|, NaN with one arm
  n_arms                   how many arms scored this pair (0, 1 or 2)
  seq_arm_agreement        both_high | both_low | discordant | middle | single_arm |
                           percentile_withheld (scored, panel below --min-peptides) |
                           no_data
  seq_percentile_reliable  1 when every contributing arm met --min-peptides
  is_positive_control      1 for peptides listed in --controls
  plus any flags the arms carried: nettcr_peptide_in_training,
  nettcr_input_complete, pmtnet_eligible, pmtnet_skip_reason, pmtnet_alpha_ignored
"""
import argparse
import os
import sys

import pandas as pd

from m4_seq_common import ensure_parent, read_table, within_clonotype_percentile, write_summary

KEY = ["pair_id", "tcr_id", "peptide", "allele"]
CARRY = ["cdr3a", "cdr3b", "nettcr_input_complete", "nettcr_peptide_in_training",
         "nettcr_model", "pmtnet_eligible", "pmtnet_skip_reason", "pmtnet_alpha_ignored"]


def load_arm(paths, score_col, label):
    """Concatenate one arm's per-chunk TSVs (Module 3 fans out by file; so does this)."""
    if not paths:
        return None
    frames = []
    for p in paths:
        df = read_table(p)
        missing = [c for c in ("pair_id", "tcr_id", "peptide") if c not in df.columns]
        if missing:
            sys.exit("[%s] not a Module 4 %s table: missing %s"
                     % (os.path.basename(p), label, missing))
        if score_col not in df.columns:
            sys.exit("[%s] has no %s column" % (os.path.basename(p), score_col))
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    before = len(out)
    out = out.drop_duplicates(subset="pair_id", keep="first")
    if len(out) != before:
        print("[WARN] %s: %d duplicate pair_id row(s) dropped across %d file(s)"
              % (label, before - len(out), len(paths)), file=sys.stderr)
    for c in ("allele", "cdr3a", "cdr3b"):
        if c not in out.columns:
            out[c] = ""
    out[score_col] = pd.to_numeric(out[score_col], errors="coerce")
    print("[consolidate] %s: %d rows, %d scored, %d clonotypes"
          % (label, len(out), int(out[score_col].notna().sum()), out["tcr_id"].nunique()))
    return out


def add_percentile(df, score_col, pct_col, group_col, min_peptides):
    """Within-clonotype percentile plus the panel size it was computed over."""
    df = df.copy()
    df[pct_col] = within_clonotype_percentile(
        df, group_col, score_col, higher_is_better=True, min_peptides=min_peptides)
    basis = (df.assign(_s=pd.to_numeric(df[score_col], errors="coerce"))
               .groupby(df[group_col].astype(str))["_s"].transform("count"))
    df[pct_col.replace("_percentile", "_basis_n")] = basis.astype(int)
    return df


def main():
    ap = argparse.ArgumentParser(
        description="Consolidate Module 4 sequence-arm predictors on a within-clonotype "
                    "percentile scale")
    ap.add_argument("--nettcr", nargs="*", default=[], help="m4_nettcr_predict.py output(s)")
    ap.add_argument("--pmtnet", nargs="*", default=[], help="m4_pmtnet_predict.py output(s)")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--summary", help="output .summary (default: <out> with .summary)")
    ap.add_argument("--group-col", default="tcr_id",
                    help="what a 'clonotype' is for the percentile (default tcr_id)")
    ap.add_argument("--min-peptides", type=int, default=3,
                    help="fewest scored peptides a clonotype needs for a percentile "
                         "(default 3; below this the percentile is NA, not a high score)")
    ap.add_argument("--high", type=float, default=75.0,
                    help="percentile at or above which an arm counts as high (default 75)")
    ap.add_argument("--low", type=float, default=25.0,
                    help="percentile at or below which an arm counts as low (default 25)")
    ap.add_argument("--controls",
                    help="file of known-positive peptides, one per line (e.g. the "
                         "influenza control) -- flagged and reported in the summary so "
                         "the README's stated limitation stays checkable")
    a = ap.parse_args()

    if not (a.nettcr or a.pmtnet):
        sys.exit("give --nettcr and/or --pmtnet")
    if a.low >= a.high:
        sys.exit("--low (%.1f) must be below --high (%.1f)" % (a.low, a.high))

    nt = load_arm(a.nettcr, "nettcr_score", "NetTCR-2.2")
    pm = load_arm(a.pmtnet, "pmtnet_score", "pMTnet")

    if nt is not None:
        nt = add_percentile(nt, "nettcr_score", "nettcr_percentile",
                            a.group_col, a.min_peptides)
    if pm is not None:
        pm = add_percentile(pm, "pmtnet_score", "pmtnet_percentile",
                            a.group_col, a.min_peptides)

    # outer join: a pair scored by one arm only is kept, with the other arm NA
    nt_cols = (["pair_id", "tcr_id", "peptide", "allele", "cdr3a", "cdr3b",
                "nettcr_score", "nettcr_percentile", "nettcr_basis_n"]
               + [c for c in CARRY if nt is not None and c in nt.columns
                  and c.startswith("nettcr") and c != "nettcr_score"])
    pm_cols = (["pair_id", "tcr_id", "peptide", "allele", "cdr3b",
                "pmtnet_rank", "pmtnet_score", "pmtnet_percentile", "pmtnet_basis_n"]
               + [c for c in CARRY if pm is not None and c in pm.columns
                  and c.startswith("pmtnet") and c not in ("pmtnet_score", "pmtnet_rank")])
    if nt is not None and pm is not None:
        left = nt[[c for c in dict.fromkeys(nt_cols) if c in nt.columns]]
        right = pm[[c for c in dict.fromkeys(pm_cols) if c in pm.columns]]
        shared = [c for c in ("tcr_id", "peptide", "allele", "cdr3b") if c in right.columns]
        df = left.merge(right.drop(columns=shared), on="pair_id", how="outer")
        # a pair present in only one arm has NaN in the other arm's key copies
        for c in ("tcr_id", "peptide", "allele"):
            if c in left.columns and c in pm.columns:
                fill = pm.set_index("pair_id")[c]
                df[c] = df[c].fillna(df["pair_id"].map(fill))
        only_nt = len(set(nt["pair_id"]) - set(pm["pair_id"]))
        only_pm = len(set(pm["pair_id"]) - set(nt["pair_id"]))
        if only_nt or only_pm:
            print("[WARN] %d pair(s) only in the NetTCR table and %d only in the pMTnet "
                  "table -- kept, with the missing arm NA" % (only_nt, only_pm),
                  file=sys.stderr)
    elif nt is not None:
        df = nt[[c for c in dict.fromkeys(nt_cols) if c in nt.columns]].copy()
        df["pmtnet_rank"] = pd.NA
        df["pmtnet_score"] = pd.NA
        df["pmtnet_percentile"] = pd.NA
        df["pmtnet_basis_n"] = 0
    else:
        df = pm[[c for c in dict.fromkeys(pm_cols) if c in pm.columns]].copy()
        df["cdr3a"] = df.get("cdr3a", "")
        df["nettcr_score"] = pd.NA
        df["nettcr_percentile"] = pd.NA
        df["nettcr_basis_n"] = 0

    ntp = pd.to_numeric(df["nettcr_percentile"], errors="coerce")
    pmp = pd.to_numeric(df["pmtnet_percentile"], errors="coerce")

    df["n_arms"] = ntp.notna().astype(int) + pmp.notna().astype(int)
    df["seq_percentile_mean"] = pd.concat([ntp, pmp], axis=1).mean(axis=1, skipna=True)
    df["seq_percentile_delta"] = (ntp - pmp).abs()

    scored_any = (pd.to_numeric(df["nettcr_score"], errors="coerce").notna()
                  | pd.to_numeric(df["pmtnet_score"], errors="coerce").notna())

    def agreement(r):
        n, p = r["_ntp"], r["_pmp"]
        if pd.isna(n) and pd.isna(p):
            # a pair can be scored by a tool and still have no percentile, when its
            # clonotype's panel is below --min-peptides: say which of the two it is.
            return "percentile_withheld" if r["_scored"] else "no_data"
        if pd.isna(n) or pd.isna(p):
            return "single_arm"
        if n >= a.high and p >= a.high:
            return "both_high"
        if n <= a.low and p <= a.low:
            return "both_low"
        if (n >= a.high and p <= a.low) or (p >= a.high and n <= a.low):
            return "discordant"
        return "middle"

    df["_ntp"], df["_pmp"], df["_scored"] = ntp, pmp, scored_any
    df["seq_arm_agreement"] = df.apply(agreement, axis=1)
    df = df.drop(columns=["_ntp", "_pmp", "_scored"])
    for c in ("nettcr_percentile", "pmtnet_percentile", "seq_percentile_mean",
              "seq_percentile_delta"):
        df[c] = pd.to_numeric(df[c], errors="coerce").round(2)

    # reliability: every arm that contributed a percentile had a big enough panel
    nt_ok = ntp.isna() | (pd.to_numeric(df.get("nettcr_basis_n"), errors="coerce")
                          >= a.min_peptides)
    pm_ok = pmp.isna() | (pd.to_numeric(df.get("pmtnet_basis_n"), errors="coerce")
                          >= a.min_peptides)
    df["seq_percentile_reliable"] = ((df["n_arms"] > 0) & nt_ok & pm_ok).astype(int)

    # positive controls
    controls = set()
    if a.controls and os.path.exists(a.controls):
        with open(a.controls) as fh:
            controls = {l.strip().upper() for l in fh
                        if l.strip() and not l.startswith("#")}
    df["is_positive_control"] = df["peptide"].astype(str).str.upper().isin(controls).astype(int)

    front = ["pair_id", "tcr_id", "peptide", "allele", "cdr3a", "cdr3b",
             "nettcr_score", "nettcr_percentile", "nettcr_basis_n",
             "pmtnet_rank", "pmtnet_score", "pmtnet_percentile", "pmtnet_basis_n",
             "seq_percentile_mean", "seq_percentile_delta", "n_arms",
             "seq_arm_agreement", "seq_percentile_reliable", "is_positive_control"]
    cols = [c for c in front if c in df.columns] + [c for c in df.columns if c not in front]
    df = df[cols].sort_values(["tcr_id", "seq_percentile_mean"],
                              ascending=[True, False], na_position="last")

    ensure_parent(a.out)
    df.to_csv(a.out, sep="\t", index=False)

    # ---- report ----
    print("\n=== consolidated sequence arm ===")
    print("  pairs=%d clonotypes=%d  arms present: NetTCR=%s pMTnet=%s"
          % (len(df), df["tcr_id"].nunique(), nt is not None, pm is not None))
    print("  agreement: %s" % df["seq_arm_agreement"].value_counts().to_dict())
    thin = df[(df["n_arms"] > 0) & (df["seq_percentile_reliable"] == 0)]
    if len(thin):
        print("  %d pair(s) in clonotypes with fewer than %d scored peptides -- "
              "percentile withheld" % (len(thin), a.min_peptides))
    ctrl = df[df["is_positive_control"] == 1]
    ctrl_line = ""
    if len(ctrl):
        med = pd.to_numeric(ctrl["seq_percentile_mean"], errors="coerce").median()
        ctrl_line = "control_median_percentile=%.1f" % med if pd.notna(med) else ""
        print("  %d positive-control pair(s), median consolidated percentile %s"
              % (len(ctrl), "%.1f" % med if pd.notna(med) else "NA"))
        print("  (Sanity check: the characterised control epitopes should sit high in "
              "both arms. If they do not, the arms are not working on this panel and "
              "nothing below them should be read as evidence.)")
    elif a.controls:
        print("  [WARN] none of the --controls peptides appear in this panel",
              file=sys.stderr)
    print("  Reminder: per-arm evidence, not a call. Peptides outside the predictors' "
          "training distributions (non-canonical in particular) are inconclusive by "
          "design -- see nettcr_peptide_in_training.")

    summary_path = a.summary or (os.path.splitext(a.out)[0] + ".summary")
    ensure_parent(summary_path)
    ag = df["seq_arm_agreement"].value_counts().to_dict()
    write_summary(summary_path, "Module4_sequence_consolidation", __file__, len(df),
                  extra="clonotypes=%d arms=%d agreement=%s %s"
                        % (df["tcr_id"].nunique(),
                           int(nt is not None) + int(pm is not None), ag, ctrl_line))
    print("Wrote %s" % a.out)


if __name__ == "__main__":
    main()
