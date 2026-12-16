#!/usr/bin/env python3
"""
Build the score table (my_scores.tsv) that tesla_calibration.py --scores consumes.

Joins this pipeline's per-peptide evidence onto the TESLA validated-neoepitope set.
Two join keys, deliberately different:

  (peptide, MHC)  MHCflurry presentation and PRIME rank are allele-specific, so they are
                  joined on the peptide AND its restricting allele. For PRIME this means
                  picking the peptide's OWN allele column (%Rank_A0201 for A*02:01), not
                  %Rank_bestAllele -- a best-of-N column is an artefact of how many
                  alleles were scored, not a property of the peptide.
  peptide         Self distance and Atlas distance are allele-agnostic (they compare
                  sequences, not presentation), so they join on the peptide alone.

This is the uploaded merge_tesla_inputs.py with its hardcoded filenames replaced by a
CLI; the allele parsing, the own-allele PRIME column selection and the join pattern are
unchanged. MHCflurry input is expected to come from new_mhcflurry_run.py, which predicts
per single-allele genotype and so emits a real `allele` column; a table carrying only
best_allele is accepted via --mhc-allele-col but logs a warning, because best-of-N
presentation scores are not comparable across rows.
"""
from __future__ import annotations
import argparse
import sys

import numpy as np
import pandas as pd


def read_any(path: str) -> pd.DataFrame:
    d = (pd.read_excel(path) if str(path).endswith((".xlsx", ".xls"))
         else pd.read_csv(path, sep=None, engine="python"))
    d.columns = [c.strip() for c in d.columns]
    return d


def prime_col(allele: str, kind: str = "%Rank") -> str:
    """A*02:01 -> %Rank_A0201 (PRIME's per-allele column naming)."""
    tag = str(allele).replace("HLA-", "").replace("*", "").replace(":", "")
    return f"{kind}_{tag}"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tesla", required=True,
                    help="TESLA table (mmc4.xlsx or TSV) -- supplies the peptide x allele key")
    ap.add_argument("--prime", required=True, help="PRIME output table")
    ap.add_argument("--mhcflurry", required=True,
                    help="MHCflurry presentation table (per-allele; new_mhcflurry_run.py)")
    ap.add_argument("--self-distance", default=None, help="self_distance.tsv")
    ap.add_argument("--atlas-distance", default=None, help="atlas_distance.tsv")
    ap.add_argument("--pmhc-col", default="PMHC",
                    help="TESLA column holding <allele>_<...>; split on '_' for the allele")
    ap.add_argument("--epitope-col", default="ALT_EPI_SEQ",
                    help="TESLA column holding the mutant peptide sequence")
    ap.add_argument("--mhc-allele-col", default="allele",
                    help="allele column in --mhcflurry (default: allele; "
                         "best_allele is accepted but warned about)")
    ap.add_argument("--out", default="my_scores.tsv")
    args = ap.parse_args()

    # ---- key: peptide x restricting allele, from TESLA ----
    tesla = read_any(args.tesla)
    for col in (args.pmhc_col, args.epitope_col):
        if col not in tesla.columns:
            sys.exit(f"--tesla has no {col!r} column; got {list(tesla.columns)}")
    tesla["MHC"] = tesla[args.pmhc_col].astype(str).str.split("_").str[0]
    tesla["peptide"] = tesla[args.epitope_col].astype(str).str.strip().str.upper()
    key = tesla[["peptide", "MHC"]].drop_duplicates()
    print(f"[tesla] {len(key)} unique peptide x allele pairs, {key.MHC.nunique()} alleles")

    # ---- PRIME: each peptide's own-allele column ----
    prime = read_any(args.prime)
    pc = next((c for c in prime.columns if c.lower() == "peptide"), None)
    if pc is None:
        sys.exit(f"--prime has no peptide column; got {list(prime.columns)}")
    prime = prime.rename(columns={pc: "peptide"})
    prime["peptide"] = prime.peptide.astype(str).str.strip().str.upper()
    prime = prime.drop_duplicates("peptide").merge(key, on="peptide", how="right")

    prime["prime_rank"] = [
        r[prime_col(r.MHC)] if prime_col(r.MHC) in prime.columns else np.nan
        for _, r in prime.iterrows()]
    prime["prime_rankbinding"] = [
        r[prime_col(r.MHC, "%RankBinding")] if prime_col(r.MHC, "%RankBinding") in prime.columns
        else np.nan
        for _, r in prime.iterrows()]
    wanted = {prime_col(a) for a in key.MHC.unique()}
    absent = sorted(wanted - set(prime.columns))
    if absent:
        print(f"[prime] no own-allele column for: {', '.join(absent)} -> NaN rank "
              "(run PRIME with those alleles rather than falling back to best-of-N)",
              file=sys.stderr)

    # ---- MHCflurry: per-allele presentation, joined on (peptide, allele) ----
    mhc = read_any(args.mhcflurry)
    pc = next((c for c in mhc.columns if c.lower() == "peptide"), None)
    if pc is None:
        sys.exit(f"--mhcflurry has no peptide column; got {list(mhc.columns)}")
    mhc = mhc.rename(columns={pc: "peptide"})
    mhc["peptide"] = mhc.peptide.astype(str).str.strip().str.upper()
    acol = args.mhc_allele_col
    if acol not in mhc.columns:
        alt = "best_allele" if "best_allele" in mhc.columns else None
        if alt is None:
            sys.exit(f"--mhcflurry has no {acol!r} column; got {list(mhc.columns)}")
        acol = alt
    if acol == "best_allele":
        print("[mhcflurry] joining on best_allele: these are best-of-N scores and are not "
              "comparable across rows; re-run per single-allele genotype "
              "(new_mhcflurry_run.py) for a calibration-grade table", file=sys.stderr)
    mhc = mhc.rename(columns={acol: "MHC"})
    keep = ["peptide", "MHC"] + [c for c in ("presentation_percentile", "presentation_score",
                                             "affinity", "affinity_percentile",
                                             "processing_score") if c in mhc.columns]
    mhc = mhc[keep].drop_duplicates(["peptide", "MHC"])

    scores = (key
              .merge(mhc, on=["peptide", "MHC"], how="left")
              .merge(prime[["peptide", "MHC", "prime_rank", "prime_rankbinding"]],
                     on=["peptide", "MHC"], how="left"))

    # ---- allele-agnostic axes join on the peptide alone ----
    for path, cols, label in ((args.self_distance, ["self_distance", "pct_identity"], "self"),
                              (args.atlas_distance, ["atlas_distance_classI"], "atlas")):
        if not path:
            print(f"[{label}] not given; its columns are absent from {args.out}",
                  file=sys.stderr)
            continue
        d = read_any(path)
        pc = next((c for c in d.columns if c.lower() == "peptide"), None)
        if pc is None:
            sys.exit(f"--{label}-distance has no peptide column; got {list(d.columns)}")
        d = d.rename(columns={pc: "peptide"})
        d["peptide"] = d.peptide.astype(str).str.strip().str.upper()
        have = [c for c in cols if c in d.columns]
        if not have:
            print(f"[{label}] none of {cols} present; skipped", file=sys.stderr)
            continue
        scores = scores.merge(d[["peptide"] + have].drop_duplicates("peptide"),
                              on="peptide", how="left")

    scores.to_csv(args.out, sep="\t", index=False)
    print(f"wrote {args.out}: {len(scores)} rows")
    print(scores.notna().sum().to_string())


if __name__ == "__main__":
    main()
