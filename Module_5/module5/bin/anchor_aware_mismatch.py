#!/usr/bin/env python3
"""
Anchor-aware cross-reactivity screen
====================================

Percent identity to the nearest self peptide is a poor proxy for
cross-reactivity risk: WHERE the differences sit matters more than HOW MANY
there are. Anchor residues (P2 and P-omega for HLA class I) are buried in the
binding groove and are largely invisible to the TCR, so two peptides differing
only at anchors present an essentially identical surface to a T cell. Two
peptides differing at solvent-exposed, TCR-facing positions do not.

This script takes the output of nearest_self_distance.py (or
ligand_atlas_distance.py) and splits each peptide's mismatches against its
nearest self / observed ligand into:

    anchor mismatches       P2 and P-omega  (plus P1/P3 if --secondary-anchors)
    TCR-facing mismatches   everything else   <- the number that matters

and assigns a risk tier:

    HIGH    0-1 TCR-facing mismatches   surface nearly identical to self
    MEDIUM  2   TCR-facing mismatches
    LOW     >=3 TCR-facing mismatches

Only same-length pairs can be compared position-by-position; rows whose
nearest neighbour differs in length are reported as "length-mismatch" and
skipped (they cannot be aligned without gaps, and a gapped alignment would
make the position assignment ambiguous).

Usage
  python anchor_aware_mismatch.py --table self_distance.tsv --out anchor_mismatch.tsv
  python anchor_aware_mismatch.py --table atlas_distance.tsv \\
      --query-col nearest_peptide_classI --label-col label --plot anchor_mismatch.png
"""
from __future__ import annotations
import argparse, sys
import numpy as np
import pandas as pd

OI = {"blue": "#0072B2", "orange": "#E69F00", "vermillion": "#D55E00",
      "green": "#009E73", "grey": "#999999"}
TIER_COL = {"HIGH": OI["vermillion"], "MEDIUM": OI["orange"], "LOW": OI["green"]}


def anchor_positions(L, secondary=False):
    """0-based anchor indices for a class I peptide of length L."""
    a = {1, L - 1}                    # P2 and P-omega
    if secondary:
        a |= {0, 2}                   # P1, P3 as secondary anchors
    return {i for i in a if 0 <= i < L}


def compare(target, query, secondary=False):
    if len(target) != len(query):
        return None
    L = len(target)
    anc = anchor_positions(L, secondary)
    mism = [i for i, (a, b) in enumerate(zip(target, query)) if a != b]
    anc_mm = [i for i in mism if i in anc]
    tcr_mm = [i for i in mism if i not in anc]
    n = len(tcr_mm)
    tier = "HIGH" if n <= 1 else ("MEDIUM" if n == 2 else "LOW")
    pattern = "".join("." if t == q else "x" for t, q in zip(target, query))
    anc_str = "".join("A" if i in anc else "-" for i in range(L))
    return dict(n_mismatch=len(mism), n_anchor_mismatch=len(anc_mm),
                n_tcr_facing_mismatch=n,
                anchor_mismatch_pos="+".join(str(i + 1) for i in anc_mm),
                tcr_facing_mismatch_pos="+".join(str(i + 1) for i in tcr_mm),
                pct_identity=round(100 * (L - len(mism)) / L, 1),
                mismatch_pattern=pattern, anchor_map=anc_str,
                crossreactivity_risk=tier)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--target-col", default="peptide")
    ap.add_argument("--query-col", default=None,
                    help="default: auto-detect nearest_self_peptide / nearest_peptide*")
    ap.add_argument("--label-col", default="label")
    ap.add_argument("--secondary-anchors", action="store_true",
                    help="also treat P1 and P3 as anchors (more conservative)")
    ap.add_argument("--out", default="anchor_mismatch.tsv")
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()

    d = pd.read_csv(args.table, sep=None, engine="python")
    d.columns = [c.strip() for c in d.columns]
    qc = args.query_col
    if qc is None:
        qc = next((c for c in d.columns if c.startswith("nearest_self_peptide")), None) \
             or next((c for c in d.columns if c.startswith("nearest_peptide")), None)
    if qc is None or args.target_col not in d.columns:
        sys.exit(f"need {args.target_col!r} and a nearest-peptide column; have {list(d.columns)}")
    print(f"[cols] target={args.target_col!r}  query={qc!r}")

    rows = []
    for _, r in d.iterrows():
        t, q = str(r[args.target_col]).upper(), str(r[qc]).upper()
        base = {"peptide": t, "nearest": q, "length": len(t)}
        if args.label_col in d.columns:
            base["label"] = r[args.label_col]
        res = compare(t, q, args.secondary_anchors)
        if res is None:
            base.update(crossreactivity_risk="length-mismatch")
        else:
            base.update(res)
        rows.append(base)
    out = pd.DataFrame(rows)
    order = {"HIGH": 0, "MEDIUM": 1, "LOW": 2, "length-mismatch": 3}
    out = out.sort_values(["crossreactivity_risk", "n_tcr_facing_mismatch"],
                          key=lambda s: s.map(order) if s.name == "crossreactivity_risk" else s)
    out.to_csv(args.out, sep="\t", index=False)

    show = [c for c in ["peptide", "nearest", "label", "pct_identity", "n_mismatch",
                        "n_anchor_mismatch", "n_tcr_facing_mismatch",
                        "tcr_facing_mismatch_pos", "crossreactivity_risk"] if c in out.columns]
    print("\n" + out[show].to_string(index=False))
    print(f"\nwrote {args.out}")
    vc = out.crossreactivity_risk.value_counts().to_dict()
    print("risk tiers:", vc)
    hi = out[out.crossreactivity_risk == "HIGH"]
    if len(hi):
        print(f"[!] HIGH cross-reactivity risk (<=1 TCR-facing mismatch): "
              f"{', '.join(hi.peptide)}")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg"); import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
        p = out[out.crossreactivity_risk != "length-mismatch"].copy()
        p = p.sort_values("n_tcr_facing_mismatch")
        n = len(p)
        fig, ax = plt.subplots(figsize=(8.5, max(3.0, 0.36 * n + 1.8)))
        ax.barh(range(n), p.n_tcr_facing_mismatch,
                color=[TIER_COL[t] for t in p.crossreactivity_risk],
                edgecolor="black", lw=0.5)
        ax.barh(range(n), -p.n_anchor_mismatch, color=OI["grey"],
                edgecolor="black", lw=0.5, alpha=0.7)
        ax.set_yticks(range(n))
        lbl = [f"{r.peptide}  vs  {r.nearest}" for r in p.itertuples()]
        ax.set_yticklabels(lbl, fontsize=7.5, family="monospace")
        if "label" in p.columns:
            for t, l in zip(ax.get_yticklabels(), p["label"]):
                if "pos" in str(l).lower():
                    t.set_color(OI["blue"]); t.set_fontweight("bold")
        ax.axvline(0, color="black", lw=0.9)
        ax.axvline(2.5, color=OI["green"], ls="--", lw=1.4)
        ax.text(2.55, -0.9, "LOW risk threshold\n(>=3 TCR-facing)", fontsize=7.5,
                color=OI["green"], va="top")
        ax.set_xlabel("anchor mismatches  \u2190 | \u2192  TCR-facing mismatches", fontsize=9.5)
        ax.set_title("Anchor-aware cross-reactivity screen vs nearest self peptide",
                     fontsize=11, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(handles=[Patch(facecolor=TIER_COL["HIGH"], label="HIGH (\u22641 TCR-facing)"),
                           Patch(facecolor=TIER_COL["MEDIUM"], label="MEDIUM (2)"),
                           Patch(facecolor=TIER_COL["LOW"], label="LOW (\u22653)"),
                           Patch(facecolor=OI["grey"], alpha=0.7, label="anchor mismatches")],
                  frameon=False, fontsize=8, loc="lower right")
        fig.tight_layout(); fig.savefig(args.plot, dpi=150, bbox_inches="tight")
        print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()
