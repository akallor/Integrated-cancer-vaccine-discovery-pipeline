#!/usr/bin/env python3
"""Module 4, sequence arm -- NetTCR-2.2 wrapper.

Turns the module's (clonotype, peptide, allele) samplesheet into NetTCR-2.2's own
input CSV, dispatches NetTCR, and writes one normalised TSV keyed back to the
samplesheet so the consolidation step can put it on the within-clonotype percentile
scale alongside pMTnet.

NO NetTCR WRAPPER WAS UPLOADED -- this file is written against the public
NetTCR-2.2 interface (github.com/mnielLab/NetTCR-2.2), not against a script of yours.
Everything taken from that interface is marked `# NETTCR IFACE` below; everything
guessed is marked `# GUESS`. Check those lines against your checkout before the first
real run.

NetTCR interface this wrapper targets
  input  : comma-separated, columns  peptide,A1,A2,A3,B1,B2,B3      # NETTCR IFACE
           (A3/B3 are CDR3a/CDR3b; A1,A2,B1,B2 are the germline CDR1/CDR2 loops)
  run    : python src/predict.py --test_data <csv> --outdir <dir> \
                                --model_name <name> --model_type {pan|peptide|pretrained}
  output : <outdir>/<model_name>_prediction.csv                     # NETTCR IFACE
  webserver variant:
           python src/make_webserver_prediction.py -d <repo> -i <csv> -o <dir> [-a 10]

Usage
  m4_nettcr_predict.py --pairs pairs.csv --repo /opt/NetTCR-2.2 \
      --model-type pan --model-name nettcr_pan --out nettcr_<base>.tsv
  m4_nettcr_predict.py --pairs pairs.csv --dry-run --out nettcr_<base>.tsv
      # builds and validates the NetTCR input, writes the prepared CSV, calls nothing

Output columns
  pair_id tcr_id cdr3a cdr3b peptide allele
  nettcr_score                 raw NetTCR output, higher = more likely binder
  nettcr_model                 model_name/model_type actually dispatched
  nettcr_input_complete        all six CDR loops present (pan model needs them)
  nettcr_peptide_in_training   peptide seen in --train-peptides, else 0/NA

Why that last column exists: the root README's stated limitation for this arm is that
both sequence predictors are inconclusive for peptides outside their training
distribution. A NetTCR score for an unseen non-canonical peptide is reported, never
suppressed, but it is flagged so the consolidation step and the reader can see it.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys

import pandas as pd

from m4_seq_common import (bad_sequences, ensure_parent, pick, read_pairs,
                           read_table, write_summary)

NETTCR_COLS = ["peptide", "A1", "A2", "A3", "B1", "B2", "B3"]          # NETTCR IFACE
# order matters: 'prediction' is NetTCR-2.2's own name; the rest are fallbacks so a
# differently-named score column in your checkout does not silently become NaN.
SCORE_CANDIDATES = ["prediction", "pred", "score", "binder_pred", "nettcr_prediction"]


def load_cdr12_table(path):
    """V gene -> (CDR1, CDR2) for alpha and beta.

    NetTCR-2.2's pan model takes all six loops. The uploaded Module 4 code only ever
    carries CDR3b (`generate_complete_sequences.py` keys on it), so CDR1/2 have to come
    either from samplesheet columns or from an IMGT-derived table. Expected columns:
    v_gene, cdr1, cdr2  (gene spelled as IMGT does, e.g. TRAV8-3, TRBV19).
    """
    df = read_table(path)
    g = pick(df.columns, "v_gene", "gene", "v", "vgene")
    c1 = pick(df.columns, "cdr1", "cdr1_aa", "cdr1aa")
    c2 = pick(df.columns, "cdr2", "cdr2_aa", "cdr2aa")
    if not (g and c1 and c2):
        sys.exit("[%s] needs v_gene, cdr1 and cdr2 columns; found %s"
                 % (os.path.basename(path), list(df.columns)))
    out = {}
    for _, r in df.iterrows():
        key = str(r[g]).strip().upper()
        if key:
            out[key] = (str(r[c1]).strip().upper(), str(r[c2]).strip().upper())
    return out


def fill_cdr12(df, table):
    """Fill empty cdr1a/cdr2a/cdr1b/cdr2b from the V-gene table where possible."""
    if not table:
        return df, 0
    filled = 0
    for chain, vcol in (("a", "v_alpha"), ("b", "v_beta")):
        for i, row in df.iterrows():
            v = str(row.get(vcol, "")).strip().upper()
            if not v or v not in table:
                continue
            c1, c2 = table[v]
            if not row["cdr1%s" % chain] and c1:
                df.at[i, "cdr1%s" % chain] = c1
                filled += 1
            if not row["cdr2%s" % chain] and c2:
                df.at[i, "cdr2%s" % chain] = c2
                filled += 1
    return df, filled


def build_nettcr_input(pairs):
    """Samplesheet -> NetTCR's 7-column frame, one row per distinct CDR set x peptide."""
    nt = pd.DataFrame({
        "peptide": pairs["peptide"],
        "A1": pairs["cdr1a"], "A2": pairs["cdr2a"], "A3": pairs["cdr3a"],
        "B1": pairs["cdr1b"], "B2": pairs["cdr2b"], "B3": pairs["cdr3b"],
    })
    return nt.drop_duplicates().reset_index(drop=True)


def find_prediction_file(outdir, model_name, before):
    """Locate NetTCR's output. Prefers the documented `<model_name>_prediction.csv`;
    falls back to whatever CSV the run newly created (make_webserver_prediction.py does
    not document its filename).                                              # GUESS
    """
    named = os.path.join(outdir, "%s_prediction.csv" % model_name)
    if os.path.exists(named):
        return named
    now = set(glob.glob(os.path.join(outdir, "*.csv")))
    fresh = sorted(now - before, key=os.path.getmtime)
    if fresh:
        return fresh[-1]
    if now:
        return sorted(now, key=os.path.getmtime)[-1]
    return None


def main():
    ap = argparse.ArgumentParser(description="NetTCR-2.2 wrapper for Module 4's sequence arm")
    ap.add_argument("--pairs", required=True,
                    help="samplesheet: tcr_id,peptide,allele[,cdr3a,cdr3b,cdr1a,...,v_alpha,v_beta]")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--summary", help="output .summary (default: <out> with .summary)")
    ap.add_argument("--prepared-out", help="also keep the NetTCR input CSV at this path")
    ap.add_argument("--repo", help="NetTCR-2.2 checkout (contains src/predict.py)")
    ap.add_argument("--model-name", default="nettcr_pan",
                    help="NetTCR --model_name; also names its output CSV")
    ap.add_argument("--model-type", default="pan", choices=["pan", "peptide", "pretrained"],
                    help="NetTCR --model_type")
    ap.add_argument("--mode", default="predict", choices=["predict", "webserver"],
                    help="src/predict.py, or src/make_webserver_prediction.py (TCRbase-scaled)")
    ap.add_argument("--alpha", type=float, default=10.0,
                    help="webserver mode only: TCRbase scaling factor (-a)")
    ap.add_argument("--python", default=sys.executable,
                    help="interpreter for the NetTCR environment (TF/keras live there)")
    ap.add_argument("--work-dir", default="nettcr_work", help="scratch dir for NetTCR IO")
    ap.add_argument("--cdr12-table", help="v_gene,cdr1,cdr2 table to fill missing CDR1/2")
    ap.add_argument("--train-peptides",
                    help="one peptide per line: NetTCR's training peptides, for the "
                         "out-of-distribution flag")
    ap.add_argument("--extra", default="", help="extra args appended to the NetTCR command")
    ap.add_argument("--dry-run", action="store_true",
                    help="build and validate the NetTCR input, write it, call nothing")
    a = ap.parse_args()

    pairs = read_pairs(a.pairs, required=("tcr_id", "peptide"))
    print("[nettcr] %d samplesheet rows, %d clonotypes, %d peptides"
          % (len(pairs), pairs["tcr_id"].nunique(), pairs["peptide"].nunique()))

    # ---- sequence sanity: report, do not drop ----
    for col in ("peptide", "cdr3a", "cdr3b"):
        bad = bad_sequences(pairs[col])
        if len(bad):
            print("[WARN] %d row(s) have a non-residue character in %s: %s"
                  % (len(bad), col, bad.head(5).tolist()), file=sys.stderr)

    if a.cdr12_table:
        pairs, filled = fill_cdr12(pairs, load_cdr12_table(a.cdr12_table))
        print("[nettcr] filled %d CDR1/CDR2 fields from %s" % (filled, a.cdr12_table))

    six = ["cdr1a", "cdr2a", "cdr3a", "cdr1b", "cdr2b", "cdr3b"]
    complete = pairs[six].apply(lambda r: all(len(str(v)) > 0 for v in r), axis=1)
    pairs["nettcr_input_complete"] = complete.astype(int)
    if not complete.all():
        missing_cols = sorted({c for c in six if (pairs[c].str.len() == 0).any()})
        msg = ("%d/%d rows lack at least one of the six CDR loops (empty: %s). "
               "NetTCR-2.2's pan model is trained on all six; rows are passed through "
               "with the loop left blank and flagged nettcr_input_complete=0. Supply "
               "--cdr12-table, or V genes in the samplesheet, to fill them."
               % (int((~complete).sum()), len(pairs), missing_cols))
        print("[WARN] " + msg, file=sys.stderr)

    nt = build_nettcr_input(pairs)
    os.makedirs(a.work_dir, exist_ok=True)
    in_csv = os.path.join(a.work_dir, "nettcr_input.csv")
    nt.to_csv(in_csv, index=False)
    print("[nettcr] wrote %s (%d unique CDR-set x peptide rows)" % (in_csv, len(nt)))
    if a.prepared_out:
        ensure_parent(a.prepared_out)
        nt.to_csv(a.prepared_out, index=False)

    ensure_parent(a.out)
    summary_path = a.summary or (os.path.splitext(a.out)[0] + ".summary")
    ensure_parent(summary_path)

    # ---- dispatch ----
    scores = None
    model_label = "%s/%s" % (a.model_name, a.model_type)
    if a.dry_run:
        print("[DRY RUN] NetTCR not called. Review %s above." % in_csv)
    else:
        if not a.repo:
            sys.exit("--repo (NetTCR-2.2 checkout) is required unless --dry-run")
        outdir = os.path.join(a.work_dir, "nettcr_out")
        os.makedirs(outdir, exist_ok=True)
        before = set(glob.glob(os.path.join(outdir, "*.csv")))
        if a.mode == "predict":
            script = os.path.join(a.repo, "src", "predict.py")
            cmd = [a.python, script, "--test_data", os.path.abspath(in_csv),
                   "--outdir", os.path.abspath(outdir),
                   "--model_name", a.model_name, "--model_type", a.model_type]
        else:
            script = os.path.join(a.repo, "src", "make_webserver_prediction.py")
            cmd = [a.python, script, "-d", os.path.abspath(a.repo),
                   "-i", os.path.abspath(in_csv), "-o", os.path.abspath(outdir),
                   "-a", str(a.alpha)]
        if not os.path.exists(script):
            sys.exit("NetTCR entry point not found: %s (is --repo right?)" % script)
        if a.extra:
            cmd += a.extra.split()
        print("[nettcr] $ " + " ".join(cmd))
        # cwd=repo: NetTCR resolves its model checkpoints and src/ imports relative to
        # the repository root.                                                 # GUESS
        subprocess.run(cmd, check=True, cwd=a.repo)

        pred_path = find_prediction_file(outdir, a.model_name, before)
        if not pred_path:
            sys.exit("NetTCR produced no CSV in %s" % outdir)
        print("[nettcr] reading %s" % pred_path)
        pred = pd.read_csv(pred_path)
        score_col = pick(pred.columns, *SCORE_CANDIDATES)
        if not score_col:
            sys.exit("no score column in %s; looked for %s, found %s"
                     % (pred_path, SCORE_CANDIDATES, list(pred.columns)))
        key = [c for c in NETTCR_COLS if c in pred.columns]
        if "peptide" not in key or not any(c in key for c in ("A3", "B3")):
            sys.exit("%s does not carry its input columns back (%s); cannot key the "
                     "scores to the samplesheet" % (pred_path, list(pred.columns)))
        scores = (pred[key + [score_col]]
                  .rename(columns={score_col: "nettcr_score"})
                  .drop_duplicates(subset=key))
        # empty CDR loops round-trip through CSV as NaN; the samplesheet side holds ''
        for c in key:
            scores[c] = scores[c].fillna("").astype(str).str.strip().str.upper()
        print("[nettcr] %d scored rows, score column '%s'" % (len(scores), score_col))

    # ---- join back to the samplesheet key ----
    out = pairs[["pair_id", "tcr_id", "cdr3a", "cdr3b", "peptide", "allele",
                 "nettcr_input_complete"]].copy()
    if scores is not None:
        left = out.assign(A3=pairs["cdr3a"], B3=pairs["cdr3b"],
                          A1=pairs["cdr1a"], A2=pairs["cdr2a"],
                          B1=pairs["cdr1b"], B2=pairs["cdr2b"])
        key = [c for c in NETTCR_COLS if c in scores.columns]
        out = left.merge(scores, on=key, how="left").drop(
            columns=[c for c in ("A1", "A2", "A3", "B1", "B2", "B3") if c in left.columns])
        unscored = int(out["nettcr_score"].isna().sum())
        if unscored:
            print("[WARN] %d/%d rows came back without a score -- kept as NA, not 0"
                  % (unscored, len(out)), file=sys.stderr)
    else:
        out["nettcr_score"] = pd.NA
    out["nettcr_model"] = model_label if not a.dry_run else "DRY_RUN"

    # ---- training-distribution flag ----
    if a.train_peptides and os.path.exists(a.train_peptides):
        with open(a.train_peptides) as fh:
            train = {l.strip().upper() for l in fh if l.strip() and not l.startswith("#")}
        out["nettcr_peptide_in_training"] = out["peptide"].isin(train).astype(int)
        n_out = int((out["nettcr_peptide_in_training"] == 0).sum())
        print("[nettcr] %d/%d rows carry a peptide NOT in NetTCR's training set -- "
              "scores for those are reported but are out-of-distribution"
              % (n_out, len(out)))
    else:
        out["nettcr_peptide_in_training"] = pd.NA

    out.to_csv(a.out, sep="\t", index=False)
    scored = int(pd.to_numeric(out["nettcr_score"], errors="coerce").notna().sum())
    write_summary(summary_path,
                  "DRY_RUN NetTCR-2.2" if a.dry_run else "NetTCR-2.2",
                  __file__, len(out),
                  extra="model=%s scored=%d complete_cdrs=%d clonotypes=%d"
                        % (model_label, scored, int(out["nettcr_input_complete"].sum()),
                           out["tcr_id"].nunique()))
    print("Wrote %s" % a.out)


if __name__ == "__main__":
    main()
