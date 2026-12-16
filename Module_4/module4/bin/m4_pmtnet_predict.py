#!/usr/bin/env python3
"""Module 4, sequence arm -- pMTnet wrapper.

Builds pMTnet's three-column input from the module's (clonotype, peptide, allele)
samplesheet, dispatches pMTnet, and writes one normalised TSV keyed back to the
samplesheet for the consolidation step.

NO pMTnet WRAPPER WAS UPLOADED -- this file is written against the public pMTnet
interface (github.com/tianshilu/pMTnet), not against a script of yours. Lines taken
from that interface are marked `# PMTNET IFACE`; guesses are marked `# GUESS`.

pMTnet interface this wrapper targets
  input  : CSV with exactly the columns  CDR3,Antigen,HLA                # PMTNET IFACE
           CDR3 is the TCR-BETA CDR3 only; pMTnet takes no alpha chain.
  run    : python pMTnet.py -input <csv> -library <dir> -output <dir> \
                            -output_log <file>                           # PMTNET IFACE
  output : a table of CDR3, Antigen, HLA and a rank, written into -output; the rank is
           the percentile of the predicted binding strength against 10,000 random TCRs
           for the same pMHC, so LOWER IS STRONGER.                      # PMTNET IFACE
           The output filename is not documented, so this wrapper takes whatever CSV
           the run created and falls back to parsing -output_log.        # GUESS

Direction, made explicit: pMTnet's rank is inverted here into
`pmtnet_score = 1 - rank` so that, as with NetTCR, a larger number means more likely
reactive. The consolidation step ranks on that, which is the only way the two arms can
share one percentile scale. The raw rank is kept beside it; nothing is thrown away.

Usage
  m4_pmtnet_predict.py --pairs pairs.csv --repo /opt/pMTnet --library /opt/pMTnet/library \
      --out pmtnet_<base>.tsv
  m4_pmtnet_predict.py --pairs pairs.csv --dry-run --out pmtnet_<base>.tsv

Output columns
  pair_id tcr_id cdr3b peptide allele
  pmtnet_rank        raw pMTnet percentile rank, 0-1, LOWER = stronger
  pmtnet_rank_pct    the same as a 0-100 percentage, for readability
  pmtnet_score       1 - pmtnet_rank, HIGHER = stronger (what consolidation ranks on)
  pmtnet_eligible    1 if the row was submitted (class I, CDR3b present, length in range)
  pmtnet_skip_reason why it was not, when it was not
  pmtnet_alpha_ignored  1 where the samplesheet had a CDR3a that pMTnet cannot use
"""
import argparse
import glob
import os
import re
import subprocess
import sys

import pandas as pd

from m4_seq_common import (bad_sequences, ensure_parent, pick, read_pairs,
                           write_summary)

PMTNET_COLS = ["CDR3", "Antigen", "HLA"]                                  # PMTNET IFACE
RANK_CANDIDATES = ["Rank", "rank", "percentile_rank", "pred_rank", "Rank_percentile"]
CLASS_II_PREFIX = re.compile(r"^HLA-(DR|DQ|DP)", re.I)


def classify_rows(pairs, min_len, max_len):
    """Mark which samplesheet rows pMTnet can actually take.

    Rows are never dropped: they stay in the output with pmtnet_eligible=0 and a
    reason, the way Module 3's predictors report unmatched samples instead of
    silently losing them.
    """
    reasons = []
    for _, r in pairs.iterrows():
        pep, cdr3b, allele = r["peptide"], r["cdr3b"], r["allele"]
        if not cdr3b:
            reasons.append("no_cdr3b")
        elif not pep:
            reasons.append("no_peptide")
        elif not allele:
            reasons.append("no_allele")
        elif CLASS_II_PREFIX.match(allele):
            # pMTnet's HLA library is class I; a class-II allele is a run-level error
            # of the samplesheet, not a prediction of zero.
            reasons.append("class_II_allele")
        elif not (min_len <= len(pep) <= max_len):
            reasons.append("peptide_len_%d" % len(pep))
        else:
            reasons.append("")
    pairs = pairs.copy()
    pairs["pmtnet_skip_reason"] = reasons
    pairs["pmtnet_eligible"] = (pairs["pmtnet_skip_reason"] == "").astype(int)
    return pairs


def supported_alleles(library):
    """Alleles the installed library has a sequence for, if that file can be found.

    pMTnet ships HLA pseudo-sequences in its library directory; the exact filename is
    not documented, so this globs for it and returns None when nothing matches rather
    than guessing a schema.                                                  # GUESS
    """
    if not library or not os.path.isdir(library):
        return None
    cands = []
    for pat in ("*hla*seq*", "*HLA*seq*", "*hla*", "*HLA*"):
        cands += glob.glob(os.path.join(library, "**", pat), recursive=True)
    for path in cands:
        if not os.path.isfile(path) or os.path.getsize(path) > 20_000_000:
            continue
        try:
            df = pd.read_csv(path, sep=None, engine="python", dtype=str, nrows=50000)
        except Exception:
            continue
        col = pick(df.columns, "hla", "allele", "HLA")
        if col is None and len(df.columns):
            col = df.columns[0]
        vals = {str(v).strip() for v in df[col].dropna()}
        hits = {v for v in vals if v.upper().startswith("HLA-") or "*" in v}
        if len(hits) >= 20:
            print("[pmtnet] HLA library read from %s (%d alleles)" % (path, len(hits)))
            return hits
    return None


def find_output_table(outdir, before, log_path):
    """pMTnet's result table: a newly written CSV in -output, else the -output_log."""
    now = set(glob.glob(os.path.join(outdir, "*.csv")))
    fresh = sorted(now - before, key=os.path.getmtime)
    for path in reversed(fresh):
        return path
    if now:
        return sorted(now, key=os.path.getmtime)[-1]
    if log_path and os.path.exists(log_path):
        return log_path
    return None


def main():
    ap = argparse.ArgumentParser(description="pMTnet wrapper for Module 4's sequence arm")
    ap.add_argument("--pairs", required=True,
                    help="samplesheet: tcr_id,peptide,allele[,cdr3b,cdr3a,...]")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--summary", help="output .summary (default: <out> with .summary)")
    ap.add_argument("--prepared-out", help="also keep the pMTnet input CSV at this path")
    ap.add_argument("--repo", help="pMTnet checkout (contains pMTnet.py)")
    ap.add_argument("--library", help="pMTnet -library directory (trained models, HLA "
                                      "sequences, background TCRs, Atchley factors)")
    ap.add_argument("--python", default=sys.executable,
                    help="interpreter for the pMTnet environment (keras/TF live there)")
    ap.add_argument("--work-dir", default="pmtnet_work", help="scratch dir for pMTnet IO")
    ap.add_argument("--min-pep-len", type=int, default=8)
    # pMTnet is a class-I model; 8-15 is the class-I ligand range the rest of the
    # pipeline uses (Module 3 applies the same bound). Not a documented pMTnet limit.
    ap.add_argument("--max-pep-len", type=int, default=15)                 # GUESS
    ap.add_argument("--check-library-alleles", action="store_true",
                    help="report samplesheet alleles the installed library lacks")
    ap.add_argument("--extra", default="", help="extra args appended to the pMTnet command")
    ap.add_argument("--dry-run", action="store_true",
                    help="build and validate the pMTnet input, write it, call nothing")
    a = ap.parse_args()

    pairs = read_pairs(a.pairs, required=("tcr_id", "peptide"))
    print("[pmtnet] %d samplesheet rows, %d clonotypes, %d peptides"
          % (len(pairs), pairs["tcr_id"].nunique(), pairs["peptide"].nunique()))

    for col in ("peptide", "cdr3b"):
        bad = bad_sequences(pairs[col])
        if len(bad):
            print("[WARN] %d row(s) have a non-residue character in %s: %s"
                  % (len(bad), col, bad.head(5).tolist()), file=sys.stderr)

    pairs["pmtnet_alpha_ignored"] = (pairs["cdr3a"].str.len() > 0).astype(int)
    if pairs["pmtnet_alpha_ignored"].any():
        print("[NOTE] %d row(s) carry a CDR3a. pMTnet scores the beta chain only, so "
              "clonotypes that differ only in alpha get identical pMTnet scores. The "
              "structure arm is where the alpha chain enters."
              % int(pairs["pmtnet_alpha_ignored"].sum()))

    pairs = classify_rows(pairs, a.min_pep_len, a.max_pep_len)
    skipped = pairs.loc[pairs["pmtnet_eligible"] == 0, "pmtnet_skip_reason"]
    if len(skipped):
        print("[WARN] %d/%d rows not submitted to pMTnet: %s"
              % (len(skipped), len(pairs), skipped.value_counts().to_dict()),
              file=sys.stderr)

    if a.check_library_alleles:
        sup = supported_alleles(a.library)
        if sup:
            used = set(pairs.loc[pairs["pmtnet_eligible"] == 1, "allele"])
            missing = sorted(used - sup)
            if missing:
                print("[WARN] library has no sequence for %s -- pMTnet will fail or "
                      "return nothing for those rows" % missing, file=sys.stderr)
        else:
            print("[NOTE] could not locate an HLA list in --library; allele check skipped")

    sub = pairs[pairs["pmtnet_eligible"] == 1]
    pm = (pd.DataFrame({"CDR3": sub["cdr3b"], "Antigen": sub["peptide"], "HLA": sub["allele"]})
          .drop_duplicates().reset_index(drop=True))

    os.makedirs(a.work_dir, exist_ok=True)
    in_csv = os.path.join(a.work_dir, "pmtnet_input.csv")
    pm.to_csv(in_csv, index=False)
    print("[pmtnet] wrote %s (%d unique CDR3b x peptide x allele rows)" % (in_csv, len(pm)))
    if a.prepared_out:
        ensure_parent(a.prepared_out)
        pm.to_csv(a.prepared_out, index=False)

    ensure_parent(a.out)
    summary_path = a.summary or (os.path.splitext(a.out)[0] + ".summary")
    ensure_parent(summary_path)

    # ---- dispatch ----
    scores = None
    if a.dry_run:
        print("[DRY RUN] pMTnet not called. Review %s above." % in_csv)
    elif len(pm) == 0:
        print("[WARN] no eligible rows -- pMTnet not called", file=sys.stderr)
    else:
        if not (a.repo and a.library):
            sys.exit("--repo and --library are both required unless --dry-run")
        script = os.path.join(a.repo, "pMTnet.py")
        if not os.path.exists(script):
            sys.exit("pMTnet.py not found in --repo %s" % a.repo)
        outdir = os.path.join(a.work_dir, "pmtnet_out")
        os.makedirs(outdir, exist_ok=True)
        log_path = os.path.join(outdir, "output.log")
        before = set(glob.glob(os.path.join(outdir, "*.csv")))
        cmd = [a.python, script,
               "-input", os.path.abspath(in_csv),
               "-library", os.path.abspath(a.library),
               "-output", os.path.abspath(outdir),
               "-output_log", os.path.abspath(log_path)]
        if a.extra:
            cmd += a.extra.split()
        print("[pmtnet] $ " + " ".join(cmd))
        # cwd=repo: pMTnet.py loads its keras models by relative path.        # GUESS
        subprocess.run(cmd, check=True, cwd=a.repo)

        res_path = find_output_table(outdir, before, log_path)
        if not res_path:
            sys.exit("pMTnet produced no output table in %s" % outdir)
        print("[pmtnet] reading %s" % res_path)
        res = pd.read_csv(res_path, sep=None, engine="python")
        rank_col = pick(res.columns, *RANK_CANDIDATES, contains="rank")
        c3 = pick(res.columns, "CDR3", "cdr3", "cdr3b")
        ag = pick(res.columns, "Antigen", "antigen", "peptide", "Peptide")
        hl = pick(res.columns, "HLA", "hla", "allele")
        if not (rank_col and c3 and ag and hl):
            sys.exit("could not read %s: need CDR3, Antigen, HLA and a rank column; "
                     "found %s" % (res_path, list(res.columns)))
        scores = res[[c3, ag, hl, rank_col]].copy()
        scores.columns = ["CDR3", "Antigen", "HLA", "pmtnet_rank"]
        for c in PMTNET_COLS:
            scores[c] = scores[c].fillna("").astype(str).str.strip().str.upper()
        scores["pmtnet_rank"] = pd.to_numeric(scores["pmtnet_rank"], errors="coerce")
        scores = scores.drop_duplicates(subset=PMTNET_COLS)
        print("[pmtnet] %d scored rows, rank column '%s'" % (len(scores), rank_col))

    # ---- join back to the samplesheet key ----
    out = pairs[["pair_id", "tcr_id", "cdr3b", "peptide", "allele",
                 "pmtnet_eligible", "pmtnet_skip_reason", "pmtnet_alpha_ignored"]].copy()
    if scores is not None:
        left = out.assign(CDR3=pairs["cdr3b"], Antigen=pairs["peptide"], HLA=pairs["allele"])
        out = (left.merge(scores, on=PMTNET_COLS, how="left")
                   .drop(columns=PMTNET_COLS))
        miss = int(out.loc[out["pmtnet_eligible"] == 1, "pmtnet_rank"].isna().sum())
        if miss:
            print("[WARN] %d eligible row(s) came back without a rank -- kept as NA, "
                  "not as a weak binder" % miss, file=sys.stderr)
    else:
        out["pmtnet_rank"] = pd.NA

    rank = pd.to_numeric(out["pmtnet_rank"], errors="coerce")
    if rank.notna().any() and rank.max() > 1.5:
        # some builds report the rank already as a percentage              # GUESS
        print("[NOTE] ranks exceed 1 (max %.3f); treating them as percentages"
              % rank.max())
        out["pmtnet_rank_pct"] = rank
        rank = rank / 100.0
        out["pmtnet_rank"] = rank
    else:
        out["pmtnet_rank_pct"] = (rank * 100.0).round(4)
    out["pmtnet_score"] = (1.0 - rank).round(6)

    out.to_csv(a.out, sep="\t", index=False)
    scored = int(rank.notna().sum())
    write_summary(summary_path,
                  "DRY_RUN pMTnet" if a.dry_run else "pMTnet",
                  __file__, len(out),
                  extra="submitted=%d scored=%d skipped=%d clonotypes=%d"
                        % (len(pm), scored, int((out["pmtnet_eligible"] == 0).sum()),
                           out["tcr_id"].nunique()))
    print("Wrote %s" % a.out)


if __name__ == "__main__":
    main()
