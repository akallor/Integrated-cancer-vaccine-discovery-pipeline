#!/usr/bin/env python3
"""
m4_select_controls.py -- the sequence arm -> structure arm hand-off.

The structure arm does not model every pair: it models the controls the sequence arm
picked. The project's 29/09/2026 deck puts it plainly (slide 6): "Structural approach:
Identify the strength of the pMHC-TCR interactions using their 3D structures, taking
2 positive & 2 negative controls identified in the sequence-based approach." So the two
arms are chained, and this script is the link.

  m4_select_controls.py --consolidated seq_consolidated.tsv --out pairs.csv \
      [--n-positive 2] [--n-negative 2] [--group-col tcr_id] [--keep <peptide>...]

Selection, per clonotype, from m4_consolidate_seq.py's table:
  * positives: the --n-positive highest seq_percentile_mean
  * negatives: the --n-negative lowest seq_percentile_mean
  * any row with is_positive_control=1 is always kept, whatever its percentile. The flu
    control is the module's calibration point precisely because both tools rank it well;
    dropping it would remove the one pair that says whether the arm is discriminating.
  * --keep <peptide> forces a peptide in (the deck also carries named negative controls,
    e.g. HLLQVGLRWQR for TCR1 and the NY-ESO SLLMWITQC).

Rows the sequence arm could not place are NOT selected as negatives. A peptide with
seq_arm_agreement of 'no_data' or 'percentile_withheld', or seq_percentile_reliable=0, has
no percentile to be at the bottom of; treating an unscored pair as a negative control is
how an out-of-distribution peptide gets mistaken for a confirmed non-binder. They are
reported and skipped, and --allow-unreliable overrides that if you really mean it.

The output is the structure arm's samplesheet (the schema in assets/README.txt), so the
selection is auditable: it carries the percentile each row was chosen on and why.
"""

import argparse
import csv
import sys

from m4_resolve_mhc import SAMPLESHEET_COLUMNS

OUT_COLUMNS = SAMPLESHEET_COLUMNS + [
    "selected_as", "seq_percentile_mean", "seq_arm_agreement", "is_positive_control",
]

UNPLACED = {"no_data", "percentile_withheld"}


def read_rows(path):
    with open(path, newline="") as fh:
        sample = fh.read(8192)
        fh.seek(0)
        first = sample.splitlines()[0] if sample.splitlines() else ""
        delim = "\t" if "\t" in first else ","
        return list(csv.DictReader(fh, delimiter=delim))


def num(row, key):
    try:
        return float(row.get(key, "") or "nan")
    except ValueError:
        return float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--consolidated", required=True,
                    help="m4_consolidate_seq.py output (seq_consolidated.tsv)")
    ap.add_argument("--out", default="pairs.csv")
    ap.add_argument("--n-positive", type=int, default=2,
                    help="per clonotype, the N highest percentiles (deck: 2)")
    ap.add_argument("--n-negative", type=int, default=2,
                    help="per clonotype, the N lowest percentiles (deck: 2)")
    ap.add_argument("--group-col", default="tcr_id")
    ap.add_argument("--keep", nargs="*", default=[],
                    help="peptides to select whatever their percentile")
    ap.add_argument("--allow-unreliable", action="store_true",
                    help="also select pairs the sequence arm could not place")
    ap.add_argument("--id-prefix", default=None,
                    help="job id prefix; default is the clonotype name")
    args = ap.parse_args()

    rows = read_rows(args.consolidated)
    if not rows:
        sys.exit(f"[m4_select_controls] {args.consolidated}: no data rows")
    for req in (args.group_col, "peptide"):
        if req not in rows[0]:
            sys.exit(f"[m4_select_controls] {args.consolidated}: missing column '{req}' "
                     f"(found: {list(rows[0])}). Is this m4_consolidate_seq.py output?")
    if "seq_percentile_mean" not in rows[0]:
        sys.exit(f"[m4_select_controls] {args.consolidated} has no 'seq_percentile_mean': "
                 "run m4_consolidate_seq.py over the NetTCR and/or pMTnet tables first.")

    keep = {p.strip().upper() for p in args.keep if p.strip()}

    groups = {}
    for row in rows:
        groups.setdefault(row[args.group_col] or "unknown", []).append(row)

    selected, skipped = [], []
    for gname, grp in sorted(groups.items()):
        placed, unplaced = [], []
        for row in grp:
            agreement = (row.get("seq_arm_agreement") or "").strip()
            reliable = (row.get("seq_percentile_reliable") or "1").strip()
            pct = num(row, "seq_percentile_mean")
            if agreement in UNPLACED or reliable == "0" or pct != pct:
                unplaced.append(row)
            else:
                placed.append(row)

        pool = placed + (unplaced if args.allow_unreliable else [])
        for row in unplaced:
            if not args.allow_unreliable:
                skipped.append((gname, row.get("peptide", ""),
                                row.get("seq_arm_agreement") or "no percentile"))

        pool.sort(key=lambda r: num(r, "seq_percentile_mean"), reverse=True)

        # Slice the two ends, but never let a row be labelled by a slice it only falls into
        # because the panel is small: with 3 placed pairs, top-2 and bottom-2 overlap, and
        # labelling the overlap "positive" purely because the top slice was assigned first
        # would call a 25th-percentile pair a positive control.
        # Cap each slice so the two cannot overlap: a panel of 2 gives one positive and one
        # negative rather than two of each, which is the honest reading of "top N / bottom N"
        # on a short panel.
        k_pos = min(args.n_positive, max(len(pool) // 2, 1)) if args.n_positive else 0
        k_neg = min(args.n_negative, len(pool) - k_pos) if args.n_negative else 0
        top = pool[:k_pos]
        bottom = pool[len(pool) - k_neg:] if k_neg else []
        both = {id(r) for r in top} & {id(r) for r in bottom}
        if k_pos < args.n_positive or k_neg < args.n_negative:
            print(f"  [{gname}] only {len(pool)} pair(s) placed by the sequence arm: taking "
                  f"{k_pos} positive and {k_neg} negative instead of "
                  f"{args.n_positive}/{args.n_negative}")

        # Nor by a tie: two pairs on the same percentile cannot be each other's positive and
        # negative control, whichever side the sort happened to put them.
        top_pcts = {num(r, "seq_percentile_mean") for r in top if id(r) not in both}
        bot_pcts = {num(r, "seq_percentile_mean") for r in bottom if id(r) not in both}
        tied = top_pcts & bot_pcts

        chosen = {}
        for row, side in [(r, "positive") for r in top] + [(r, "negative") for r in bottom]:
            pct = num(row, "seq_percentile_mean")
            why = "middle" if (id(row) in both or pct in tied) else side
            chosen.setdefault(id(row), (row, why))
        n_middle = sum(1 for _, why in chosen.values() if why == "middle")
        if n_middle:
            print(f"  [{gname}] {n_middle} pair(s) selected but NOT labelled positive or "
                  f"negative: on this panel the two ends overlap or tie on percentile, and "
                  f"two pairs on the same percentile cannot be each other's positive and "
                  f"negative control. They are modelled and marked 'middle'.")
        # forced keeps: the characterised controls, in or out of the top/bottom N
        for row in grp:
            pep = (row.get("peptide") or "").strip().upper()
            if (row.get("is_positive_control") or "0").strip() == "1":
                chosen.setdefault(id(row), (row, "positive_control"))
            elif pep in keep:
                chosen.setdefault(id(row), (row, "forced_keep"))

        for row, why in chosen.values():
            selected.append((gname, row, why))

    if not selected:
        sys.exit("[m4_select_controls] nothing selected: every pair was unplaced by the "
                 "sequence arm. Check seq_arm_agreement / seq_percentile_reliable, or pass "
                 "--allow-unreliable if you intend to model unscored pairs.")

    out_rows = []
    for i, (gname, row, why) in enumerate(selected, start=1):
        prefix = args.id_prefix or gname
        out = {c: "" for c in OUT_COLUMNS}
        out.update({
            "id": f"{prefix}_{i}" if args.id_prefix else f"{gname}_{why}_{i}",
            "tcr_id": gname,
            "cdr3a": (row.get("cdr3a") or "").strip(),
            "cdr3b": (row.get("cdr3b") or "").strip(),
            # the sequence arm's samplesheet names the V genes v_alpha / v_beta
            "trav": (row.get("trav") or row.get("v_alpha") or "").strip(),
            "trbv": (row.get("trbv") or row.get("v_beta") or "").strip(),
            "traj": (row.get("traj") or "").strip(),
            "trbj": (row.get("trbj") or "").strip(),
            "tcra_seq": (row.get("tcra_seq") or "").strip(),
            "tcrb_seq": (row.get("tcrb_seq") or "").strip(),
            "peptide": (row.get("peptide") or "").strip(),
            "allele": (row.get("allele") or "").strip(),
            "label": (row.get("label") or "").strip(),
            "selected_as": why,
            "seq_percentile_mean": (row.get("seq_percentile_mean") or "").strip(),
            "seq_arm_agreement": (row.get("seq_arm_agreement") or "").strip(),
            "is_positive_control": (row.get("is_positive_control") or "0").strip(),
        })
        out_rows.append(out)

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUT_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    by_why = {}
    for r in out_rows:
        by_why[r["selected_as"]] = by_why.get(r["selected_as"], 0) + 1
    print(f"[m4_select_controls] {len(out_rows)} pair(s) selected from "
          f"{len(rows)} consolidated row(s) across {len(groups)} clonotype(s) -> {args.out}")
    print(f"  selected_as: {by_why}")
    if skipped:
        print(f"  {len(skipped)} pair(s) NOT selected because the sequence arm could not "
              f"place them (use --allow-unreliable to include them):")
        for g, pep, why in skipped[:10]:
            print(f"    {g} {pep}: {why}")


if __name__ == "__main__":
    main()
