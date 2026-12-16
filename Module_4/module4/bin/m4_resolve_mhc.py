#!/usr/bin/env python3
"""
m4_resolve_mhc.py -- fill mhca_seq / mhcb_seq on a Module_4 samplesheet from an
allele -> sequence table.

Replaces the hardcoded MHC_SEQUENCE_DB in generate_complete_sequences.py (which
only knew A*11:01 and A*33:03, and picked between them with an inline peptide
test). Here the mapping is an asset table, so adding an allele is a data edit.

  m4_resolve_mhc.py --pairs pairs.csv --mhc-table mhc_sequences.tsv --out resolved_pairs.csv

Rules
  * A row that already carries mhca_seq is left alone (an explicit sequence wins
    over the table).
  * Allele lookup is exact after normalisation: HLA- prefix stripped, '*' and ':'
    kept, case-folded upper. 'HLA-A*11:01', 'A*11:01' and 'a*11:01' all match the
    table row 'A*11:01'.
  * An unresolvable allele is a hard error listing the offending rows -- never a
    silent fallback to some other allele, which is how the uploaded script's
    "A*11:01 if peptide in [...] else A*33:03" line behaved.
  * Class is inferred from the table's 'class' column when present; a class II
    row needs an mhcb_seq, and the absence of one is an error too.
"""

import argparse
import csv
import sys

SAMPLESHEET_COLUMNS = [
    "id", "tcr_id", "cdr3a", "cdr3b", "trav", "traj", "trbv", "trbj",
    "tcra_seq", "tcrb_seq", "peptide", "allele", "mhca_seq", "mhcb_seq", "label",
]


def norm_allele(a):
    a = (a or "").strip().upper()
    if a.startswith("HLA-"):
        a = a[4:]
    return a


def load_mhc_table(path):
    table = {}
    with open(path, newline="") as fh:
        # tolerate .tsv and .csv
        sample = fh.read(4096)
        fh.seek(0)
        delim = "\t" if "\t" in sample.splitlines()[0] else ","
        reader = csv.DictReader(fh, delimiter=delim)
        cols = {c.lower(): c for c in (reader.fieldnames or [])}
        if "allele" not in cols:
            sys.exit(f"[m4_resolve_mhc] {path}: no 'allele' column "
                     f"(found: {reader.fieldnames})")
        seq_col = cols.get("mhca_seq") or cols.get("sequence") or cols.get("seq")
        if not seq_col:
            sys.exit(f"[m4_resolve_mhc] {path}: no 'mhca_seq'/'sequence' column "
                     f"(found: {reader.fieldnames})")
        for row in reader:
            allele = norm_allele(row[cols["allele"]])
            if not allele:
                continue
            table[allele] = {
                "mhca_seq": (row.get(seq_col) or "").strip(),
                "mhcb_seq": (row.get(cols.get("mhcb_seq", ""), "") or "").strip(),
                "hla_class": (row.get(cols.get("class", ""), "") or "1").strip() or "1",
            }
    return table


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", required=True, help="samplesheet CSV (clonotype x peptide x allele)")
    ap.add_argument("--mhc-table", required=True, help="allele -> sequence table (TSV or CSV)")
    ap.add_argument("--out", default="resolved_pairs.csv")
    args = ap.parse_args()

    table = load_mhc_table(args.mhc_table)

    with open(args.pairs, newline="") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        first = sample.splitlines()[0] if sample.splitlines() else ""
        delim = "\t" if "\t" in first and "," not in first else ","
        rows = list(csv.DictReader(fh, delimiter=delim))

    if not rows:
        sys.exit(f"[m4_resolve_mhc] {args.pairs}: no data rows")
    for req in ("id", "peptide", "allele"):
        if req not in rows[0]:
            sys.exit(f"[m4_resolve_mhc] {args.pairs}: missing required column '{req}' "
                     f"(found: {list(rows[0])})")

    unresolved, missing_beta, resolved_n = [], [], 0
    out_rows = []
    for row in rows:
        out = {c: (row.get(c) or "").strip() for c in SAMPLESHEET_COLUMNS}
        allele = norm_allele(out["allele"])
        out["allele"] = allele
        if not out["mhca_seq"]:
            hit = table.get(allele)
            if not hit:
                unresolved.append((out["id"], allele))
            else:
                out["mhca_seq"] = hit["mhca_seq"]
                if hit["hla_class"] in ("2", "II") and not out["mhcb_seq"]:
                    out["mhcb_seq"] = hit["mhcb_seq"]
                    if not out["mhcb_seq"]:
                        missing_beta.append((out["id"], allele))
                resolved_n += 1
        out_rows.append(out)

    if unresolved:
        lines = "\n".join(f"    {i}: {a}" for i, a in unresolved)
        sys.exit(f"[m4_resolve_mhc] {len(unresolved)} row(s) have an allele that is not in "
                 f"{args.mhc_table} and no explicit mhca_seq:\n{lines}\n"
                 "  Add the allele to the table (assets/mhc_sequences.tsv) or give mhca_seq "
                 "on the samplesheet. Substituting a different allele would silently change "
                 "which complex is modelled.")
    if missing_beta:
        lines = "\n".join(f"    {i}: {a}" for i, a in missing_beta)
        sys.exit(f"[m4_resolve_mhc] class II allele(s) with no beta-chain sequence:\n{lines}")

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SAMPLESHEET_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"[m4_resolve_mhc] {len(out_rows)} row(s); {resolved_n} MHC sequence(s) resolved "
          f"from {args.mhc_table}; {len(out_rows) - resolved_n} already had mhca_seq "
          f"-> {args.out}")


if __name__ == "__main__":
    main()
