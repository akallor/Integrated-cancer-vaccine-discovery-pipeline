#!/usr/bin/env python3
"""
Build the gate table that joint_llr_calibration.py --gates consumes.

Fan-in point of Module 5: the three evidence axes that can *disqualify* a candidate
outright are joined onto one row per peptide, so the calibration step applies them as
hard gates before it scores anything.

  q_value            minimum group-FDR q per peptide (Module 2 group_fdr_recovery.tsv).
                     Minimum, not mean: a peptide is identified if ANY PSM clears the
                     threshold, so the best q is the one that matters.
  exact_self         peptide is an exact window of the reviewed human proteome.
  exact_atlas        peptide is an exact HLA Ligand Atlas (healthy presentation) ligand.
  anchor_only_atlas  differs from an Atlas ligand at anchor positions only, i.e. the
                     TCR-facing surface is identical -> cross-reactivity risk.
  self_distance      BLOSUM62 distance to the nearest self window (for --self-min).
  restricting_allele the allele the candidate is actually presented on; the calibration
                     abstains (LLR = 0) off the allele it was calibrated for.

This is the uploaded merge_panel_tables.py with its hardcoded filenames replaced by a
CLI; the join logic, the column renames and the outer/left join pattern are unchanged.
Outer joins on the two distance tables, left join on MHCflurry: a peptide missing from
the distance scans must still reach the gate table (it is then un-gated, not dropped),
whereas a peptide absent from the panel prediction has no restricting allele to attach.
"""
from __future__ import annotations
import argparse
import sys

import pandas as pd


def read_table(path: str) -> pd.DataFrame:
    """Read a TSV/CSV, sniffing the separator, and strip column whitespace."""
    d = pd.read_csv(path, sep=None, engine="python")
    d.columns = [c.strip() for c in d.columns]
    return d


def norm_peptide(d: pd.DataFrame, col: str = "peptide") -> pd.DataFrame:
    if col not in d.columns:
        sys.exit(f"no {col!r} column; got {list(d.columns)}")
    d[col] = d[col].astype(str).str.strip().str.upper()
    return d


def take(d: pd.DataFrame, cols: list[str], src: str) -> pd.DataFrame:
    """Subset to the columns that exist, warning about the ones that do not.

    A missing flag column means "this axis was not evaluated", which must not be
    confused with "evaluated and passed" -- the column is simply absent from the gate
    table and joint_llr_calibration.py skips that gate (it tests `if c in pan.columns`).
    """
    have = [c for c in cols if c in d.columns]
    missing = [c for c in cols if c not in d.columns]
    if missing:
        print(f"[{src}] absent, gate not applied: {', '.join(missing)}", file=sys.stderr)
    return d[["peptide"] + have]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-distance", required=True,
                    help="self_distance.tsv from nearest_self_distance.py")
    ap.add_argument("--atlas-distance", required=True,
                    help="atlas_distance.tsv from ligand_atlas_distance.py")
    ap.add_argument("--panel-mhc", required=True,
                    help="panel MHCflurry table, for the restricting allele")
    ap.add_argument("--group-fdr", default=None,
                    help="Module 2 group_fdr_recovery.tsv; omitted -> no q_value gate")
    ap.add_argument("--qvalue-col", default="qvalue",
                    help="q-value column in --group-fdr (default: qvalue)")
    ap.add_argument("--allele-col", default="allele",
                    help="allele column in --panel-mhc (default: allele)")
    ap.add_argument("--out", default="panel_gates.tsv")
    args = ap.parse_args()

    sd = norm_peptide(read_table(args.self_distance))
    at = norm_peptide(read_table(args.atlas_distance))
    mhc = norm_peptide(read_table(args.panel_mhc))

    sd_cols = take(sd, ["self_distance", "is_exact_self_match"], "self")
    at_cols = take(at, ["is_exact_match_classI", "anchor_only_mismatch_classI"], "atlas")

    if args.allele_col not in mhc.columns:
        sys.exit(f"--panel-mhc has no {args.allele_col!r} column; got {list(mhc.columns)}. "
                 "Predict per single-allele genotype (new_mhcflurry_run.py) so that every "
                 "row carries its own allele rather than a best-of-N best_allele.")
    mhc_cols = mhc[["peptide", args.allele_col]].drop_duplicates("peptide")

    if args.group_fdr:
        sage = read_table(args.group_fdr)
        sage = norm_peptide(sage)
        if args.qvalue_col not in sage.columns:
            sys.exit(f"--group-fdr has no {args.qvalue_col!r} column; got {list(sage.columns)}")
        q = (sage.groupby("peptide")[args.qvalue_col].min()
                 .reset_index(name="q_value"))
    else:
        print("[q] no --group-fdr given; the q_value gate is not applied", file=sys.stderr)
        q = pd.DataFrame({"peptide": pd.Series(dtype=str)})

    gates = (q.merge(sd_cols, on="peptide", how="outer")
               .merge(at_cols, on="peptide", how="outer")
               .merge(mhc_cols, on="peptide", how="left")
               .rename(columns={"is_exact_self_match": "exact_self",
                                "is_exact_match_classI": "exact_atlas",
                                "anchor_only_mismatch_classI": "anchor_only_atlas",
                                args.allele_col: "restricting_allele"}))
    gates = gates.drop_duplicates("peptide")
    gates.to_csv(args.out, sep="\t", index=False)

    n = len(gates)
    print(f"wrote {args.out}: {n} peptides, columns {list(gates.columns)}")
    for col, msg in (("exact_self", "exact self match"),
                     ("exact_atlas", "exact Atlas ligand"),
                     ("anchor_only_atlas", "anchor-only Atlas mismatch")):
        if col in gates.columns:
            k = int(gates[col].fillna(False).astype(bool).sum())
            print(f"  would gate on {msg}: {k}/{n}")


if __name__ == "__main__":
    main()
