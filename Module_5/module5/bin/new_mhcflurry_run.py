#!/usr/bin/env python3
"""
MHCflurry class-I presentation, predicted per single-allele genotype.

One predict() call per allele group, with alleles=[allele] -- a single-allele
"genotype". MHCflurry's Class1PresentationPredictor otherwise returns, for each peptide,
the BEST allele of the genotype it was given, so a table built by passing several alleles
at once carries best-of-N presentation scores: the value then depends on how many alleles
happened to be in the list, and rows are not comparable. The calibration steps downstream
fit a logistic model on these percentiles, so that inflation would go straight into the
log-odds. This is the reason this script, not the row-wise
run_mhcflurry_predictor_standalone.py, is the one the pipeline dispatches.

This is the uploaded new_mhcflurry_run.py with its hardcoded filenames replaced by a CLI
and a --dry-run mode added; the per-allele groupby is unchanged.
"""
from __future__ import annotations
import argparse
import sys

import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True,
                    help="table with a peptide column and an allele column")
    ap.add_argument("--peptide-col", default="peptide")
    ap.add_argument("--allele-col", default="allele")
    ap.add_argument("--max-len", type=int, default=15,
                    help="peptides of length >= this are dropped (MHCflurry class I limit)")
    ap.add_argument("--min-len", type=int, default=8)
    ap.add_argument("--out", default="mhcflurry_presentation.tsv")
    ap.add_argument("--sep", default="\t", help="output separator (default: tab)")
    ap.add_argument("--dry-run", action="store_true",
                    help="report the per-allele plan and exit without loading the models")
    args = ap.parse_args()

    t = pd.read_csv(args.input, sep=None, engine="python")
    t.columns = [c.strip() for c in t.columns]
    for col in (args.peptide_col, args.allele_col):
        if col not in t.columns:
            sys.exit(f"--input has no {col!r} column; got {list(t.columns)}")
    t = t.rename(columns={args.peptide_col: "peptide", args.allele_col: "allele"})
    t["peptide"] = t.peptide.astype(str).str.strip().str.upper()
    t["allele"] = t.allele.astype(str).str.strip()

    n0 = len(t)
    t = t[t.peptide.str.len().between(args.min_len, args.max_len - 1)]
    t = t.drop_duplicates(["peptide", "allele"])
    if len(t) != n0:
        print(f"[filter] {n0} -> {len(t)} rows "
              f"(length {args.min_len}-{args.max_len - 1}, deduplicated)")
    if t.empty:
        sys.exit("no peptides left after length filtering")

    plan = t.groupby("allele").peptide.nunique().sort_values(ascending=False)
    print("Per-allele plan (one single-allele genotype each):")
    print(plan.to_string())

    if args.dry_run:
        print(f"DRY_RUN: {len(t)} peptide x allele pairs over {t.allele.nunique()} alleles; "
              "models not loaded")
        return

    from mhcflurry import Class1PresentationPredictor
    p = Class1PresentationPredictor.load()

    out = []
    for allele, grp in t.groupby("allele"):
        r = p.predict(peptides=grp.peptide.tolist(), alleles=[allele],
                      include_affinity_percentile=True, verbose=0)
        r["allele"] = allele          # single-allele genotype -> no best-of-N
        out.append(r)
    res = pd.concat(out, ignore_index=True)
    res.to_csv(args.out, sep=args.sep, index=False)
    print(f"wrote {args.out}: {len(res)} rows over {t.allele.nunique()} alleles")


if __name__ == "__main__":
    main()
