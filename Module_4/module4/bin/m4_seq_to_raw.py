#!/usr/bin/env python3
"""
Adapter: the sequence arm's normalised tables -> the shapes the uploaded
module_4_concordance.py / module_4_control_diagnostics.py expect
=========================================================================

Those two scripts are Ashwin's and are vendored UNMODIFIED, so the pipeline has
to meet their input contract rather than the other way round. They read the
predictors' own output files:

  --nettcr   CSV with  peptide, A3, B3, prediction  [, A1, A2, B1, B2,
             percentile_rank, max_similarity_to_train]
  --pmtnet   CSV/TSV with  CDR3, Antigen, HLA, Rank

while m4_nettcr_predict.py and m4_pmtnet_predict.py emit a normalised TSV keyed
on the samplesheet (tcr_id, cdr3a, cdr3b, peptide, allele, nettcr_score /
pmtnet_rank). This renames columns and nothing else: no score is recomputed, no
missing value is filled, and every optional column is passed through when the
normalised table happens to carry it, because `load_nettcr` gates a row as
in-distribution on percentile_rank / similarity and silently treats every row as
scorable when neither column is present.

It also derives the COGNATE controls file the concordance script wants, which is
not the same file as the diagnostics script's labelled controls:

  module_4_control_diagnostics.py  --controls  cdr3b, peptide, label  (+tcr_id, hla, panel)
  module_4_concordance.py          --controls  cdr3b, peptide            -- EVERY row is
                                               treated as a cognate positive

So handing the labelled file straight to the concordance script would mark its
labelled NEGATIVES as cognate and invert the whole intra-tool analysis. `--cognate-out`
writes the positives-only projection, which is what that script's contract means.

Usage
  m4_seq_to_raw.py --nettcr nettcr_predictions.tsv --nettcr-out nettcr_raw.csv
  m4_seq_to_raw.py --pmtnet pmtnet_predictions.tsv --pmtnet-out pmtnet_raw.csv
  m4_seq_to_raw.py --controls controls_labelled.csv --cognate-out cognate_controls.csv
"""
from __future__ import annotations
import argparse
import sys

import pandas as pd

from m4_seq_common import pick, read_table

POSITIVE = {"positive", "pos", "p", "1", "true", "reactive", "positive_control", "cognate"}

# optional NetTCR columns load_nettcr looks for; passed through when present
NETTCR_PASSTHROUGH = {
    "cdr1a": "A1", "cdr2a": "A2", "cdr1b": "B1", "cdr2b": "B2",
    "nettcr_percentile_rank": "percentile_rank",
    "percentile_rank": "percentile_rank",
    "max_similarity_to_train": "max_similarity_to_train",
    "similarity": "similarity",
}


def nettcr_raw(path, out):
    df = read_table(path)
    cols = list(df.columns)
    pep = pick(cols, "peptide", "Antigen", contains="peptide")
    a3 = pick(cols, "cdr3a", "A3", contains="cdr3a")
    b3 = pick(cols, "cdr3b", "B3", contains="cdr3b")
    sc = pick(cols, "nettcr_score", "prediction", "score", contains="score")
    missing = [n for n, c in (("peptide", pep), ("cdr3a/A3", a3),
                              ("cdr3b/B3", b3), ("score", sc)) if c is None]
    if missing:
        raise SystemExit("[m4_seq_to_raw] %s: cannot build the NetTCR raw shape, missing "
                         "%s; got %s" % (path, missing, cols))
    raw = pd.DataFrame({
        "peptide": df[pep].astype(str).str.strip().str.upper(),
        "A3": df[a3].fillna("").astype(str).str.strip().str.upper(),
        "B3": df[b3].fillna("").astype(str).str.strip().str.upper(),
        "prediction": pd.to_numeric(df[sc], errors="coerce"),
    })
    for src, dst in NETTCR_PASSTHROUGH.items():
        c = pick(cols, src)
        if c is not None and dst not in raw.columns:
            raw[dst] = df[c]
    raw.to_csv(out, index=False, lineterminator="\n")
    print("[m4_seq_to_raw] NetTCR raw -> %s (%d rows, columns %s)"
          % (out, len(raw), list(raw.columns)))


def pmtnet_raw(path, out):
    df = read_table(path)
    cols = list(df.columns)
    b3 = pick(cols, "cdr3b", "CDR3", contains="cdr3b")
    pep = pick(cols, "peptide", "Antigen", contains="peptide")
    hla = pick(cols, "allele", "HLA", "hla", contains="hla")
    rk = pick(cols, "pmtnet_rank", "Rank", "rank", contains="rank")
    missing = [n for n, c in (("cdr3b/CDR3", b3), ("peptide/Antigen", pep),
                              ("allele/HLA", hla), ("rank/Rank", rk)) if c is None]
    if missing:
        raise SystemExit("[m4_seq_to_raw] %s: cannot build the pMTnet raw shape, missing "
                         "%s; got %s" % (path, missing, cols))
    raw = pd.DataFrame({
        "CDR3": df[b3].fillna("").astype(str).str.strip().str.upper(),
        "Antigen": df[pep].astype(str).str.strip().str.upper(),
        "HLA": df[hla].fillna("").astype(str).str.strip(),
        # Rank stays as the tool reports it: LOWER = more reactive. The vendored
        # scripts orient it themselves (pmtnet_signal = -Rank, reactivity = 1-Rank),
        # so flipping it here would invert both of them.
        "Rank": pd.to_numeric(df[rk], errors="coerce"),
    })
    raw.to_csv(out, index=False, lineterminator="\n")
    print("[m4_seq_to_raw] pMTnet raw -> %s (%d rows)" % (out, len(raw)))


def cognate_controls(path, out):
    df = read_table(path)
    df.columns = [c.strip().lower() for c in df.columns]
    cols = list(df.columns)
    b3 = pick(cols, "cdr3b", "cdr3", contains="cdr3b")
    pep = pick(cols, "peptide", "antigen", contains="peptide")
    lab = pick(cols, "label", "truth", "control", "class", contains="label")
    if b3 is None or pep is None:
        raise SystemExit("[m4_seq_to_raw] %s: cognate controls need a cdr3b column and a "
                         "peptide column; got %s" % (path, cols))
    out_df = pd.DataFrame({
        "cdr3b": df[b3].astype(str).str.strip().str.upper(),
        "peptide": df[pep].astype(str).str.strip().str.upper(),
    })
    if lab is None:
        # no label column: the file already lists cognate pairs only, which is the
        # concordance script's own contract, so pass it through unchanged
        print("[m4_seq_to_raw] %s has no label column; treating every row as cognate"
              % path, file=sys.stderr)
    else:
        keep = df[lab].astype(str).str.strip().str.lower().isin(POSITIVE)
        dropped = int((~keep).sum())
        out_df = out_df[keep.to_numpy()]
        print("[m4_seq_to_raw] %d labelled negative(s) dropped: module_4_concordance.py "
              "treats EVERY row of --controls as a cognate positive" % dropped)
    if out_df.empty:
        raise SystemExit("[m4_seq_to_raw] %s has no positive control; the concordance "
                         "script would have no cognate pair to rank" % path)
    out_df.drop_duplicates().to_csv(out, index=False, lineterminator="\n")
    print("[m4_seq_to_raw] cognate controls -> %s (%d pair(s))" % (out, len(out_df)))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nettcr"); ap.add_argument("--nettcr-out")
    ap.add_argument("--pmtnet"); ap.add_argument("--pmtnet-out")
    ap.add_argument("--controls"); ap.add_argument("--cognate-out")
    a = ap.parse_args()
    did = False
    if a.nettcr and a.nettcr_out:
        nettcr_raw(a.nettcr, a.nettcr_out); did = True
    if a.pmtnet and a.pmtnet_out:
        pmtnet_raw(a.pmtnet, a.pmtnet_out); did = True
    if a.controls and a.cognate_out:
        cognate_controls(a.controls, a.cognate_out); did = True
    if not did:
        raise SystemExit("[m4_seq_to_raw] nothing to do: give --nettcr/--nettcr-out, "
                         "--pmtnet/--pmtnet-out or --controls/--cognate-out")


if __name__ == "__main__":
    main()
