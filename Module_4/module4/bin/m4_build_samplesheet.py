#!/usr/bin/env python3
"""
m4_build_samplesheet.py -- turn the clonotype x peptide design (master.csv + labels.csv)
into a Module_4 samplesheet.

This replaces generate_complete_sequences.py, which did the same join but
(a) held three TCR variable sequences in a hardcoded TCR_SEQUENCE_DB, (b) picked the
restricting allele with an inline peptide test, and (c) emitted run_all_models.sh --
31 sequential `run_tcrmodel2.py` calls. Nextflow replaces (c); (a) and (b) become
input tables, so the design is data rather than code.

  m4_build_samplesheet.py --labels labels.csv --master master.csv \
      --tcr-db tcr_sequences.tsv --allele-map allele_map.tsv --out pairs.csv

Inputs
  --labels     CSV with at least CDR3b and peptide columns: the design, one row per
               clonotype x peptide pair to model. 'label' is carried through if present.
  --master     CSV keyed on CDR3b carrying per-clonotype metadata (tcr_id, CDR3a, V/J
               genes, and tcra_seq/tcrb_seq where they are already known). Optional.
  --tcr-db     TSV keyed on cdr3b giving tcra_seq/tcrb_seq. Optional; this is where the
               uploaded script's hardcoded TCR_SEQUENCE_DB goes.
  --allele-map TSV mapping peptide -> allele (the restricting allele for that peptide).
               Optional; --allele sets one allele for every row instead.

Rows whose allele cannot be determined are written with an empty allele and counted,
and the script exits non-zero: picking an allele by hand, as the uploaded script did,
decides which complex gets modelled and must not be a default.
"""

import argparse
import csv
import sys

from m4_resolve_mhc import SAMPLESHEET_COLUMNS

# column aliases seen in the uploaded design files
ALIASES = {
    "cdr3a": ["cdr3a", "CDR3a", "CDR3A", "cdr3_a", "cdr3alpha"],
    "cdr3b": ["cdr3b", "CDR3b", "CDR3B", "cdr3_b", "cdr3beta"],
    "peptide": ["peptide", "Peptide", "epitope", "Epitope"],
    "tcr_id": ["tcr_id", "TCR", "tcr", "clonotype", "Clonotype"],
    "allele": ["allele", "Allele", "hla", "HLA", "mhc", "MHC"],
    "label": ["label", "Label", "response", "Response"],
    "trav": ["trav", "TRAV", "v_alpha", "va"],
    "traj": ["traj", "TRAJ", "j_alpha", "ja"],
    "trbv": ["trbv", "TRBV", "v_beta", "vb"],
    "trbj": ["trbj", "TRBJ", "j_beta", "jb"],
    "tcra_seq": ["tcra_seq", "TCRa_seq", "tcra", "alpha_seq"],
    "tcrb_seq": ["tcrb_seq", "TCRb_seq", "tcrb", "beta_seq"],
}


def pick(row, key):
    for name in ALIASES.get(key, [key]):
        if name in row and (row[name] or "").strip():
            return row[name].strip()
    return ""


def read_rows(path):
    with open(path, newline="") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        first = sample.splitlines()[0] if sample.splitlines() else ""
        delim = "\t" if "\t" in first and "," not in first else ","
        return list(csv.DictReader(fh, delimiter=delim))


def read_map(path, key_field, value_field):
    out = {}
    for row in read_rows(path):
        k = pick(row, key_field) or (row.get(key_field) or "").strip()
        if k:
            out[k] = row
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--labels", required=True, help="the clonotype x peptide design")
    ap.add_argument("--master", help="per-clonotype metadata keyed on CDR3b")
    ap.add_argument("--tcr-db", help="cdr3b -> tcra_seq/tcrb_seq table")
    ap.add_argument("--allele-map", help="peptide -> allele table")
    ap.add_argument("--allele", help="one restricting allele for every row")
    ap.add_argument("--id-prefix", default="test_pep",
                    help="job id prefix (the uploaded driver used test_pep_1..31)")
    ap.add_argument("--out", default="pairs.csv")
    args = ap.parse_args()

    labels = read_rows(args.labels)
    if not labels:
        sys.exit(f"[m4_build_samplesheet] {args.labels}: no data rows")

    master = read_map(args.master, "cdr3b", None) if args.master else {}
    tcr_db = read_map(args.tcr_db, "cdr3b", None) if args.tcr_db else {}
    allele_map = read_map(args.allele_map, "peptide", None) if args.allele_map else {}

    out_rows, no_allele, no_seq = [], [], []
    for idx, row in enumerate(labels, start=1):
        cdr3b = pick(row, "cdr3b")
        peptide = pick(row, "peptide")
        if not peptide:
            sys.exit(f"[m4_build_samplesheet] {args.labels} row {idx}: no peptide column "
                     f"(found: {list(row)})")

        meta = master.get(cdr3b, {})
        seqs = tcr_db.get(cdr3b, {})

        allele = (pick(row, "allele") or pick(meta, "allele")
                  or pick(allele_map.get(peptide, {}), "allele") or args.allele or "")

        out = {c: "" for c in SAMPLESHEET_COLUMNS}
        out.update({
            "id": f"{args.id_prefix}_{idx}",
            "tcr_id": pick(row, "tcr_id") or pick(meta, "tcr_id") or (cdr3b or f"clonotype_{idx}"),
            "cdr3a": pick(row, "cdr3a") or pick(meta, "cdr3a"),
            "cdr3b": cdr3b,
            "trav": pick(row, "trav") or pick(meta, "trav"),
            "traj": pick(row, "traj") or pick(meta, "traj"),
            "trbv": pick(row, "trbv") or pick(meta, "trbv"),
            "trbj": pick(row, "trbj") or pick(meta, "trbj"),
            "tcra_seq": pick(row, "tcra_seq") or pick(meta, "tcra_seq") or pick(seqs, "tcra_seq"),
            "tcrb_seq": pick(row, "tcrb_seq") or pick(meta, "tcrb_seq") or pick(seqs, "tcrb_seq"),
            "peptide": peptide,
            "allele": allele,
            "label": pick(row, "label"),
        })
        if not allele:
            no_allele.append((out["id"], peptide))
        if not (out["tcra_seq"] and out["tcrb_seq"]) and not (
                out["trav"] and out["traj"] and out["trbv"] and out["trbj"]):
            no_seq.append((out["id"], cdr3b))
        out_rows.append(out)

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SAMPLESHEET_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"[m4_build_samplesheet] {len(out_rows)} clonotype x peptide pair(s) -> {args.out}")

    problems = []
    if no_allele:
        problems.append(f"  {len(no_allele)} row(s) with no restricting allele: "
                        + ", ".join(f"{i}({p})" for i, p in no_allele[:10])
                        + "\n  Give --allele-map, --allele, or an allele column.")
    if no_seq:
        problems.append(f"  {len(no_seq)} row(s) with neither TCR sequences nor V/J genes: "
                        + ", ".join(f"{i}({c})" for i, c in no_seq[:10])
                        + "\n  Give --tcr-db, or V/J columns so STITCHR can build them.")
    if problems:
        sys.exit("[m4_build_samplesheet] samplesheet is incomplete:\n" + "\n".join(problems))


if __name__ == "__main__":
    main()
