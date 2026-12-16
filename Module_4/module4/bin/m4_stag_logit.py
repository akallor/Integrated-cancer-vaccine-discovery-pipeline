#!/usr/bin/env python3
"""
m4_stag_logit.py -- logit-transform STAG-LLM reactivity probabilities.

get_logit_dataframe.py did exactly this, but with the probabilities themselves
hardcoded: eight model x control groups of five ranked-model probabilities written
into the source. Those numbers were one run's results, so they are an input here,
not code.

  m4_stag_logit.py --probabilities stag_probabilities.tsv --out stag_logit_values_per_tcr.tsv

Input: a TSV with one probability per row. Recognised column names
  id / Model / model        the complex or clonotype
  control / Control         positive|negative (optional)
  ranked_model / model_rank ranked_0..4 (optional)
  probability / prob / p    the STAG-LLM probability in (0, 1)

Output columns match the uploaded script's: Model, Control, "Logit score", plus the
ranked-model index and id when the input carries them.

NOTE: this transforms probabilities; it does not produce them. The STAG-LLM scoring
step that reads the predicted structures (pickled hetero-graphs under
hetero_edge_graphs/, per check_contacts.sh) is NOT in the uploaded code -- see
bin/README.txt and params.stag_score_script in Module_4.nf.
"""

import argparse
import sys

import numpy as np
import pandas as pd

ID_COLS = ["id", "Model", "model", "complex", "PDB_Name"]
CONTROL_COLS = ["control", "Control", "label", "Label"]
RANK_COLS = ["ranked_model", "model_rank", "rank", "Rank", "ranked"]
PROB_COLS = ["probability", "Probability", "prob", "p", "stag_probability", "score"]


def first_present(df, names):
    for n in names:
        if n in df.columns:
            return n
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--probabilities", required=True, nargs="+",
                    help="one or more TSVs of STAG-LLM probabilities")
    ap.add_argument("--out", default="stag_logit_values_per_tcr.tsv")
    ap.add_argument("--eps", type=float, default=1e-6,
                    help="probabilities are clipped to [eps, 1-eps]; 0 and 1 have no logit")
    args = ap.parse_args()

    frames = []
    for path in args.probabilities:
        sep = "," if path.endswith(".csv") else "\t"
        frames.append(pd.read_csv(path, sep=sep))
    df = pd.concat(frames, ignore_index=True)

    prob_col = first_present(df, PROB_COLS)
    if not prob_col:
        sys.exit(f"[m4_stag_logit] no probability column in {args.probabilities} "
                 f"(looked for {PROB_COLS}; found {list(df.columns)})")
    id_col = first_present(df, ID_COLS)
    ctrl_col = first_present(df, CONTROL_COLS)
    rank_col = first_present(df, RANK_COLS)

    p = pd.to_numeric(df[prob_col], errors="coerce")
    bad = int(p.isna().sum())
    outside = int(((p < 0) | (p > 1)).sum())
    if outside:
        sys.exit(f"[m4_stag_logit] {outside} value(s) in '{prob_col}' are outside [0, 1]; "
                 "these are probabilities, so a logit of them is undefined. "
                 "If the column is already a logit or a logistic score, do not run this step.")
    clipped = int(((p == 0) | (p == 1)).sum())
    p = p.clip(args.eps, 1 - args.eps)

    out = pd.DataFrame({
        "Model": df[id_col] if id_col else "unknown",
        "Control": (df[ctrl_col].astype(str).str.lower()
                    .map(lambda v: "positive" if v.startswith(("pos", "1", "true"))
                         else ("negative" if v.startswith(("neg", "0", "false")) else v))
                    if ctrl_col else ""),
        "Logit score": np.log(p / (1 - p)),
    })
    if rank_col:
        out.insert(1, "ranked_model", df[rank_col])
    out = out[p.notna()]

    out.to_csv(args.out, sep="\t", index=False)
    print(f"[m4_stag_logit] {len(out)} probability/probabilities logit-transformed -> {args.out}"
          + (f"; {bad} non-numeric row(s) dropped" if bad else "")
          + (f"; {clipped} value(s) at 0/1 clipped to +/-{args.eps}" if clipped else ""))
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
