#!/usr/bin/env python3
"""
PRIME %Rank heatmap: do immunogenicity scores separate positives from negatives?
=================================================================================

Rows = peptides, ordered by the chosen ranking column (most immunogenic at top).
Columns = HLA alleles. Cell = PRIME %Rank on a log colour scale (LOW = more
immunogenic). Positive controls are flagged; a side strip carries the label and
the ranking value, and the exact Mann-Whitney test is printed and annotated.

IMPORTANT - which column to rank on
-----------------------------------
`--rank-col "%Rank_bestAllele"` takes the minimum across every allele tested.
That is a BEST-OF-N statistic: with 9 alleles, a peptide with no real
immunogenicity can still post a low %Rank on whichever allele happens to suit
it. If the positive controls are all restricted by one allele, best-allele
scoring hands the negatives a free multiple-comparison advantage and destroys
the comparison. Rank on the allele each peptide was ACTUALLY tested on
(e.g. `--rank-col "%Rank_A1101"`), and use --restriction-map when different
peptides have different restrictions.

Usage
  python prime_heatmap.py --prime prime_out.tsv --positives MTFPATWTGAK LQIPWKLLK KILEGITLILK \
      --rank-col "%Rank_A1101" --out fig_prime_A1101.png
  # per-peptide restriction
  python prime_heatmap.py --prime prime_out.tsv --positives ... \
      --restriction-map restrictions.tsv --out fig_prime_restricted.png
  # the artefact, for contrast
  python prime_heatmap.py --prime prime_out.tsv --positives ... \
      --rank-col "%Rank_bestAllele" --out fig_prime_bestallele.png
"""
from __future__ import annotations
import argparse, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu

POS_C, NEG_C = "#0072B2", "#E69F00"     # Okabe-Ito


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prime", required=True, help="PRIME output table")
    ap.add_argument("--positives", nargs="+", required=True)
    ap.add_argument("--rank-col", default="%Rank_bestAllele")
    ap.add_argument("--restriction-map", default=None,
                    help="TSV with columns peptide, allele (e.g. A1101) giving the "
                         "restricting allele per peptide; overrides --rank-col")
    ap.add_argument("--out", default="fig_prime_heatmap.png")
    ap.add_argument("--vmin", type=float, default=0.001)
    ap.add_argument("--vmax", type=float, default=100.0)
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    d = pd.read_csv(args.prime, sep=None, engine="python")
    pcol = next((c for c in d.columns if c.strip().lower() == "peptide"), d.columns[0])
    d[pcol] = d[pcol].astype(str).str.strip().str.upper()
    pos = {p.strip().upper() for p in args.positives}
    d["label"] = np.where(d[pcol].isin(pos), "positive", "negative")

    allele_cols = [c for c in d.columns
                   if re.match(r"^%Rank_[A-C]\d{4}$", c.strip())]
    if not allele_cols:
        sys.exit(f"no per-allele %Rank_* columns found; got {list(d.columns)}")

    # ---- ranking value -------------------------------------------------
    if args.restriction_map:
        rm = pd.read_csv(args.restriction_map, sep=None, engine="python")
        rm.columns = [c.strip().lower() for c in rm.columns]
        rm["peptide"] = rm["peptide"].astype(str).str.strip().str.upper()
        amap = dict(zip(rm["peptide"], rm["allele"].astype(str).str.replace(r"[*:]", "",
                                                                            regex=True)))
        vals, used = [], []
        for _, r in d.iterrows():
            al = amap.get(r[pcol])
            col = f"%Rank_{al}" if al and f"%Rank_{al}" in d.columns else None
            vals.append(float(r[col]) if col else np.nan)
            used.append(al if col else "NA")
        d["_rankval"] = vals; d["_usedallele"] = used
        rank_label = "restricting allele (per peptide)"
    else:
        if args.rank_col not in d.columns:
            sys.exit(f"--rank-col {args.rank_col!r} not in table")
        d["_rankval"] = pd.to_numeric(d[args.rank_col], errors="coerce")
        d["_usedallele"] = args.rank_col.replace("%Rank_", "")
        rank_label = args.rank_col

    d = d.dropna(subset=["_rankval"]).sort_values("_rankval").reset_index(drop=True)
    n = len(d)

    # ---- statistics ----------------------------------------------------
    a = d.loc[d.label == "positive", "_rankval"]
    b = d.loc[d.label == "negative", "_rankval"]
    if len(a) and len(b):
        p = mannwhitneyu(a, b, alternative="less").pvalue
        ranks = [i + 1 for i in d.index[d.label == "positive"]]
    else:
        p, ranks = np.nan, []
    print(f"ranking on: {rank_label}")
    print(f"positive ranks (of {n}): {ranks}")
    print(f"Mann-Whitney one-sided p = {p:.4f}")

    # ---- figure --------------------------------------------------------
    M = d[allele_cols].apply(pd.to_numeric, errors="coerce").values
    M = np.clip(M, args.vmin, args.vmax)
    fig, (ax, axs) = plt.subplots(
        1, 2, figsize=(1.0 * len(allele_cols) + 6.5, 0.40 * n + 2.6),
        gridspec_kw={"width_ratios": [len(allele_cols), 2.6], "wspace": 0.06})

    im = ax.imshow(M, aspect="auto", cmap="viridis_r",
                   norm=LogNorm(vmin=args.vmin, vmax=args.vmax))
    ax.set_xticks(range(len(allele_cols)))
    ax.set_xticklabels([c.replace("%Rank_", "") for c in allele_cols],
                       rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(n))
    ax.set_yticklabels(d[pcol], fontsize=8, family="monospace")
    for t, lab in zip(ax.get_yticklabels(), d.label):
        if lab == "positive":
            t.set_color(POS_C); t.set_fontweight("bold")
    # mark the cell actually used for ranking
    for i, r in d.iterrows():
        col = f"%Rank_{r._usedallele}"
        if col in allele_cols:
            j = allele_cols.index(col)
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                       edgecolor="white", lw=1.8))
    ax.set_xlabel("HLA allele", fontsize=9)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label("PRIME %Rank  (lower = more immunogenic)", fontsize=8.5)
    cb.ax.tick_params(labelsize=7.5)

    # side strip: the ranking value, bars coloured by label
    axs.barh(range(n), d["_rankval"], color=[POS_C if l == "positive" else NEG_C
                                             for l in d.label],
             edgecolor="black", lw=0.4)
    axs.set_xscale("log"); axs.set_xlim(args.vmin, max(d["_rankval"].max() * 2, 1))
    axs.invert_xaxis()
    axs.set_ylim(n - 0.5, -0.5); axs.set_yticks([])
    axs.set_xlabel(f"{rank_label}\n(log, better \u2192)", fontsize=8.5)
    axs.tick_params(labelsize=7.5)
    axs.spines[["top", "right"]].set_visible(False)
    axs.grid(axis="x", ls=":", lw=0.5, alpha=0.6)

    title = args.title or (f"PRIME immunogenicity \u2014 ranked on {rank_label}")
    sub = (f"positive controls at ranks {ranks} of {n}   \u00b7   "
           f"Mann-Whitney one-sided p = {p:.3f}") if ranks else ""
    fig.suptitle(title + ("\n" + sub if sub else ""), fontsize=11.5, fontweight="bold")
    axs.legend(handles=[Line2D([], [], marker="s", ls="none", color=POS_C, ms=9,
                               label="positive control"),
                        Line2D([], [], marker="s", ls="none", color=NEG_C, ms=9,
                               label="negative"),
                        Line2D([], [], marker="s", ls="none", mfc="none", mec="black",
                               ms=9, label="allele used for ranking")],
               frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, -0.16))
    fig.tight_layout(rect=[0, 0.02, 1, 0.94])
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
