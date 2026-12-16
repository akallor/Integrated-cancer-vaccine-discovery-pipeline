#!/usr/bin/env python3
"""
Paired candidate-vs-nearest-self plot ("dumbbell") for Module 5
===============================================================

Renders nearest_self_distance.py output in a paired layout:

    [ candidate ] |--O- - - - - - -<>--| [ nearest self ]
      (Target)     circle        diamond      (Query)

Per row (sorted least-self first):
  * blue circle  = TARGET  (the candidate peptide), anchored at zero
  * orange diamond = QUERY (its nearest self peptide), displaced to the right
    by the self distance
  * therefore THE GAP BETWEEN THE TWO MARKERS *IS* THE SELF DISTANCE:
    wider gap = less self-like = better vaccine candidate
  * gold dashed line = median self distance; diamonds right of it are
    above-median distance from self
  * marker fill follows the self-distance colour scale (colourbar at right)

Usage
  python self_distance_dumbbell.py --table self_distance.tsv --out fig.png
  python self_distance_dumbbell.py --table self_distance.tsv --label-col label \
      --top 21 --out fig.png
"""
from __future__ import annotations
import argparse, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

BLUE   = "#4472C4"   # Target panel / circle edge
ORANGE = "#ED7D31"   # Query panel / diamond edge
GOLD   = "#FFC000"   # median rule


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", default="fig_self_distance_dumbbell.png")
    ap.add_argument("--top", type=int, default=None)
    ap.add_argument("--label-col", default=None)
    ap.add_argument("--cmap", default="Oranges")
    ap.add_argument("--title", default="Distance to nearest human self peptide")
    args = ap.parse_args()

    df = pd.read_csv(args.table, sep=None, engine="python")
    need = {"peptide", "nearest_self_peptide", "self_distance"}
    miss = need - set(df.columns)
    if miss:
        sys.exit(f"table is missing columns: {miss}")
    df = df.dropna(subset=["self_distance"]).copy()
    df = df.sort_values("self_distance", ascending=False).reset_index(drop=True)
    if args.top:
        df = df.head(args.top).reset_index(drop=True)
    n = len(df)
    if n == 0:
        sys.exit("no rows to plot")

    med = float(df["self_distance"].median())
    dmax = float(df["self_distance"].max())
    vmin, vmax = float(df["self_distance"].min()), dmax
    norm = Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap(args.cmap)

    # --- geometry: panels sized to the longest sequence they must hold -------
    CHAR_W = 0.0145                     # axis units per monospace character
    PAD    = 0.022
    len_t = int(df["peptide"].astype(str).str.len().max())
    len_q = int(df["nearest_self_peptide"].astype(str).str.len().max())
    box_wL = CHAR_W * len_t + 2 * PAD
    box_wR = CHAR_W * len_q + 2 * PAD

    x_left, x_right = 0.0, 1.0
    track_lo = box_wL + 0.045
    track_hi = x_right - box_wR - 0.045
    span = dmax * 1.10 if dmax > 0 else 1.0

    def to_track(d):
        """distance -> x; 0 sits at the target anchor, dmax near the right tick"""
        return track_lo + (d / span) * (track_hi - track_lo)

    fig, ax = plt.subplots(figsize=(11.0, max(3.2, 0.42 * n + 2.0)))

    box_y0, box_h = -0.5, float(n)
    ax.add_patch(FancyBboxPatch((x_left, box_y0), box_wL, box_h,
                                boxstyle="round,pad=0.008,rounding_size=0.018",
                                facecolor=BLUE, edgecolor="none", zorder=1))
    ax.add_patch(FancyBboxPatch((x_right - box_wR, box_y0), box_wR, box_h,
                                boxstyle="round,pad=0.008,rounding_size=0.018",
                                facecolor=ORANGE, edgecolor="none", zorder=1))

    for i, r in df.iterrows():
        y = n - 1 - i
        d = float(r.self_distance)
        x0, x1 = to_track(0.0), to_track(d)

        ax.text(x_left + box_wL / 2, y, str(r.peptide), ha="center", va="center",
                fontsize=9, color="white", zorder=3, family="monospace")
        ax.text(x_right - box_wR / 2, y, str(r.nearest_self_peptide),
                ha="center", va="center", fontsize=9, color="white", zorder=3,
                family="monospace")
        if args.label_col and args.label_col in df.columns and pd.notna(r[args.label_col]):
            ax.text(x_left - 0.012, y, str(r[args.label_col]), ha="right", va="center",
                    fontsize=7.5, color="#444444", zorder=3)

        ax.plot([x_left + box_wL, x_right - box_wR], [y, y], ls=(0, (4, 3)),
                color="black", lw=1.0, zorder=2)
        ax.plot([x_left + box_wL], [y], marker="|", ms=9, color="black", zorder=3)
        ax.plot([x_right - box_wR], [y], marker="|", ms=9, color="black", zorder=3)
        # the segment whose LENGTH is the self distance
        ax.plot([x0, x1], [y, y], "-", color=cmap(norm(d)), lw=3.0,
                solid_capstyle="round", zorder=4, alpha=0.9)
        ax.scatter([x0], [y], marker="o", s=115, color=cmap(norm(d)),
                   edgecolor=BLUE, linewidth=1.5, zorder=6)
        ax.scatter([x1], [y], marker="D", s=95, color=cmap(norm(d)),
                   edgecolor=ORANGE, linewidth=1.5, zorder=6)

    ax.axvline(to_track(med), color=GOLD, ls="--", lw=1.8, zorder=5)
    ax.text(to_track(med), n - 0.30, f"median\n{med:.3f}", ha="center", va="bottom",
            fontsize=8.5, color="#9a7300", fontweight="bold")

    step = 0.1 if span <= 0.6 else 0.2
    ticks = np.arange(0.0, span + 1e-9, step)
    ax.set_xticks([to_track(t) for t in ticks])
    ax.set_xticklabels([f"{t:.1f}" for t in ticks], fontsize=8)
    ax.set_xlabel("self distance  (gap between \u25cf Target and \u25c6 Query)", fontsize=9.5)
    ax.set_xlim(x_left - 0.10, x_right + 0.01)
    ax.set_ylim(-1.5, n + 0.6)
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.text(x_left + box_wL / 2, -0.72, "Target", ha="center", va="top",
            fontsize=9.5, color=BLUE, fontweight="bold")
    ax.text(x_right - box_wR / 2, -0.72, "Query", ha="center", va="top",
            fontsize=9.5, color=ORANGE, fontweight="bold")
    ax.set_title(args.title, fontsize=12, fontweight="bold", pad=14)

    sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.02,
                      ticks=np.round(np.linspace(vmin, vmax, 6), 3))
    cb.set_label("self distance", fontsize=9)
    cb.ax.tick_params(labelsize=8)

    ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="white", mec=BLUE,
                              mew=1.5, ms=9, label="Target (candidate peptide)"),
                       Line2D([], [], marker="D", ls="none", mfc="white", mec=ORANGE,
                              mew=1.5, ms=8, label="Query (nearest self peptide)"),
                       Line2D([], [], color=GOLD, ls="--", lw=1.8,
                              label="median self distance")],
              frameon=False, fontsize=8.5, loc="upper center",
              bbox_to_anchor=(0.5, -0.05), ncol=3)

    fig.tight_layout()
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    print(f"wrote {args.out}  ({n} peptides, median self distance {med:.4f})")
    above = df[df.self_distance >= med]
    print(f"at/above median ({len(above)}): {', '.join(above.peptide.tolist())}")


if __name__ == "__main__":
    main()
