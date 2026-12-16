#!/usr/bin/env python3
"""
m4_stitchr_fill.py -- fill tcra_seq / tcrb_seq on a Module_4 samplesheet by running
`stitchr` on the V / J / CDR3 columns.

This is stitchr.sh generalised: that script held two hand-written invocations
(`stitchr -v TRAV8-3 -j TRAJ39 -cdr3 CAVGPNNAGNMLTF > peptide3_tra.txt`); here every
row that has trav/traj/cdr3a but no tcra_seq gets the same call, and likewise for beta.

  m4_stitchr_fill.py --pairs pairs.csv --out stitched_pairs.csv [--species HUMAN]

Notes
  * `stitchrdl` must have been run once to fetch the IMGT data; this script does not
    fetch anything. If stitchr is absent, nothing is invented: rows stay unfilled and
    the script exits non-zero naming them, so the modelling step cannot run on blanks.
  * A row that already carries a sequence is never re-stitched.
  * A row with neither sequences nor V/J/CDR3 is reported, not silently passed on.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys

from m4_resolve_mhc import SAMPLESHEET_COLUMNS


def stitch(v, j, cdr3, species, binary="stitchr"):
    """Run stitchr for one chain and return the amino-acid sequence it prints."""
    cmd = [binary, "-v", v, "-j", j, "-cdr3", cdr3, "-s", species]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed: {proc.stderr.strip()[:400]}")
    # stitchr prints FASTA on stdout; keep the sequence lines only
    seq = "".join(l.strip() for l in proc.stdout.splitlines() if l and not l.startswith(">"))
    seq = re.sub(r"[^A-Za-z]", "", seq).upper()
    if not seq:
        raise RuntimeError(f"{' '.join(cmd)} produced no sequence")
    return seq


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--out", default="stitched_pairs.csv")
    ap.add_argument("--species", default="HUMAN")
    ap.add_argument("--stitchr", default="stitchr", help="path to the stitchr executable")
    args = ap.parse_args()

    with open(args.pairs, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f"[m4_stitchr_fill] {args.pairs}: no data rows")

    have_stitchr = shutil.which(args.stitchr) is not None
    filled, failures, incomplete = 0, [], []
    out_rows = []

    for row in rows:
        out = {c: (row.get(c) or "").strip() for c in SAMPLESHEET_COLUMNS}
        for chain, seq_col, v_col, j_col, cdr3_col in (
            ("alpha", "tcra_seq", "trav", "traj", "cdr3a"),
            ("beta",  "tcrb_seq", "trbv", "trbj", "cdr3b"),
        ):
            if out[seq_col]:
                continue
            v, j, cdr3 = out[v_col], out[j_col], out[cdr3_col]
            if not (v and j and cdr3):
                incomplete.append((out["id"], chain))
                continue
            if not have_stitchr:
                failures.append((out["id"], chain, f"{args.stitchr} not on PATH"))
                continue
            try:
                out[seq_col] = stitch(v, j, cdr3, args.species, args.stitchr)
                filled += 1
                print(f"[m4_stitchr_fill] {out['id']} {chain}: {v}/{j}/{cdr3} "
                      f"-> {len(out[seq_col])} aa")
            except RuntimeError as exc:
                failures.append((out["id"], chain, str(exc)))
        out_rows.append(out)

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SAMPLESHEET_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    msg = [f"[m4_stitchr_fill] {len(out_rows)} row(s); {filled} chain(s) stitched -> {args.out}"]
    if incomplete:
        msg.append(f"  {len(incomplete)} chain(s) have neither a sequence nor V/J/CDR3: "
                   + ", ".join(f"{i}:{c}" for i, c in incomplete[:10]))
    print("\n".join(msg))

    if failures:
        lines = "\n".join(f"    {i} {c}: {e}" for i, c, e in failures)
        sys.exit(f"[m4_stitchr_fill] {len(failures)} chain(s) could not be stitched:\n{lines}\n"
                 "  Run `stitchrdl` to fetch IMGT data, or supply tcra_seq/tcrb_seq directly.")
    if incomplete:
        lines = "\n".join(f"    {i}: {c}" for i, c in incomplete)
        sys.exit(f"[m4_stitchr_fill] {len(incomplete)} chain(s) left blank:\n{lines}\n"
                 "  TCRmodel2 needs both chains; supply the sequence or the V/J/CDR3 triple.")


if __name__ == "__main__":
    main()
