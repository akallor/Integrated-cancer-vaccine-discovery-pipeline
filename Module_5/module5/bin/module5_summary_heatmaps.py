#!/usr/bin/env python3
"""
Module 5 summary heatmaps: foreignness, dissimilarity, Ligand Atlas filtering
==============================================================================

Three single-column ranked heatmaps, each on its own colour scale:

  (a) fig_foreignness.png    antigen.garnish foreignness_score, ranked
  (b) fig_dissimilarity.png  antigen.garnish dissimilarity, ranked
  (c) fig_ligand_atlas.png   binary Present / Absent in the HLA Ligand Atlas

Positives and negatives are distinguished by a coloured label strip, bold
coloured peptide names, and a legend.

Data handling
-------------
* A peptide appearing under BOTH a positive and a negative label is collapsed
  to ONE row labelled positive: reactivity against any tested clonotype makes
  it a positive, while "negative" only ever means "not reactive against the
  clonotype it was screened on".
* Foreignness / dissimilarity span many orders of magnitude, so the colour
  scale is log with a floor (--floor); values at or below the floor are drawn
  in the palette's lowest colour and annotated in scientific notation.
* NA foreignness is rendered as a hatched grey cell and labelled "NA" - it
  means antigen.garnish found no IEDB alignment at all, which is NOT the same
  as a foreignness of zero and must not be silently treated as such.

Usage
  python module5_summary_heatmaps.py --table binders_immunogenicity_ranked.csv \\
      --outdir figs
  # atlas panel from a real lookup result rather than assuming absence:
  python module5_summary_heatmaps.py --table ... --atlas-hits atlas_hits.txt
"""
from __future__ import annotations
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

POS_C, NEG_C = "#0072B2", "#E69F00"          # Okabe-Ito blue / orange
POS_TOKENS = ("positive", "pos", "+ve", "reactive")


def norm_label(v: str) -> str:
    s = str(v).strip().lower()
    return "positive" if any(t in s for t in POS_TOKENS) else "negative"


def load(path):
    d = pd.read_csv(path, sep=None, engine="python")
    d.columns = [c.strip().strip('"') for c in d.columns]
    pcol = next((c for c in d.columns if c.lower() == "peptide"), d.columns[0])
    d[pcol] = d[pcol].astype(str).str.strip().str.upper()
    lcol = next((c for c in d.columns if c.lower() == "label"), None)
    d["_label"] = d[lcol].map(norm_label) if lcol else "negative"
    # collapse duplicates: positive wins
    d["_ppos"] = (d["_label"] == "positive").astype(int)
    d = (d.sort_values("_ppos", ascending=False)
           .drop_duplicates(subset=[pcol], keep="first")
           .reset_index(drop=True))
    d = d.rename(columns={pcol: "peptide"})
    return d


def col_heatmap(d, value_col, out, title, cbar_label, cmap, floor,
                fmt="{:.2g}", note=None):
    d = d.copy()
    d["_v"] = pd.to_numeric(d[value_col], errors="coerce")
    d = d.sort_values("_v", ascending=False, na_position="last").reset_index(drop=True)
    n = len(d)
    vals = d["_v"].values.astype(float)
    plot_v = np.where(np.isnan(vals), np.nan, np.clip(vals, floor, None))

    fig, (axl, ax) = plt.subplots(
        1, 2, figsize=(5.6, max(3.0, 0.34 * n + 2.0)),
        gridspec_kw={"width_ratios": [0.30, 1.0], "wspace": 0.04})

    # label strip
    strip = np.array([[1.0 if l == "positive" else 0.0] for l in d["_label"]])
    axl.imshow(strip, aspect="auto", cmap=ListedColormap([NEG_C, POS_C]),
               norm=BoundaryNorm([0, 0.5, 1], 2))
    axl.set_xticks([]); axl.set_yticks(range(n))
    axl.set_yticklabels(d["peptide"], fontsize=8.5, family="monospace")
    for t, l in zip(axl.get_yticklabels(), d["_label"]):
        t.set_color(POS_C if l == "positive" else "#333333")
        if l == "positive":
            t.set_fontweight("bold")
    axl.set_title("label", fontsize=8)

    M = plot_v.reshape(-1, 1)
    finite = plot_v[np.isfinite(plot_v)]
    vmin = max(floor, float(np.nanmin(finite))) if finite.size else floor
    vmax = float(np.nanmax(finite)) if finite.size else 1.0
    if vmax <= vmin:
        vmax = vmin * 10
    im = ax.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap,
                   norm=LogNorm(vmin=vmin, vmax=vmax))
    ax.set_facecolor("#DDDDDD")
    for i, v in enumerate(vals):
        if np.isnan(v):
            ax.add_patch(plt.Rectangle((-0.5, i - 0.5), 1, 1, facecolor="#DDDDDD",
                                       hatch="///", edgecolor="white", lw=0))
            ax.text(0, i, "NA", ha="center", va="center", fontsize=7.5, color="#555555")
        else:
            rgba = im.cmap(im.norm(max(v, floor)))
            lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
            ax.text(0, i, fmt.format(v), ha="center", va="center", fontsize=7,
                    color="white" if lum < 0.55 else "black")
    ax.set_xticks([]); ax.set_yticks([])
    cb = fig.colorbar(im, ax=ax, fraction=0.10, pad=0.06)
    cb.set_label(cbar_label, fontsize=8.5); cb.ax.tick_params(labelsize=7.5)

    fig.suptitle(title, fontsize=11, fontweight="bold")
    handles = [Patch(facecolor=POS_C, label="positive control"),
               Patch(facecolor=NEG_C, label="negative"),
               Patch(facecolor="#DDDDDD", hatch="///", label="NA (no IEDB alignment)")]
    axl.legend(handles=handles, frameon=False, fontsize=7.5,
               loc="upper center", bbox_to_anchor=(1.0, -0.02 - 1.2 / max(n, 6)), ncol=3)
    if note:
        fig.text(0.5, -0.02, note, ha="center", fontsize=7.5, color="#555555",
                 style="italic")
    fig.tight_layout(rect=[0, 0.04, 1, 0.95])
    fig.savefig(out, dpi=150, bbox_inches="tight"); plt.close(fig)
    print(f"  wrote {out}")


def atlas_panel(d, out, hits):
    d = d.sort_values(["_label", "peptide"], ascending=[False, True]).reset_index(drop=True)
    n = len(d)
    present = np.array([1 if p in hits else 0 for p in d["peptide"]])
    fig, (axl, ax) = plt.subplots(
        1, 2, figsize=(5.4, max(3.0, 0.34 * n + 2.0)),
        gridspec_kw={"width_ratios": [0.30, 1.0], "wspace": 0.04})

    strip = np.array([[1.0 if l == "positive" else 0.0] for l in d["_label"]])
    axl.imshow(strip, aspect="auto", cmap=ListedColormap([NEG_C, POS_C]),
               norm=BoundaryNorm([0, 0.5, 1], 2))
    axl.set_xticks([]); axl.set_yticks(range(n))
    axl.set_yticklabels(d["peptide"], fontsize=8.5, family="monospace")
    for t, l in zip(axl.get_yticklabels(), d["_label"]):
        t.set_color(POS_C if l == "positive" else "#333333")
        if l == "positive":
            t.set_fontweight("bold")
    axl.set_title("label", fontsize=8)

    ABSENT, PRESENT = "#56B4E9", "#D55E00"
    ax.imshow(present.reshape(-1, 1), aspect="auto",
              cmap=ListedColormap([ABSENT, PRESENT]), norm=BoundaryNorm([0, 0.5, 1], 2))
    for i, v in enumerate(present):
        ax.text(0, i, "Present" if v else "Absent", ha="center", va="center",
                fontsize=7.5, color="white", fontweight="bold")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("HLA Ligand Atlas", fontsize=9)

    n_abs = int((present == 0).sum())
    fig.suptitle(f"Normal-tissue ligand filter: {n_abs}/{n} peptides ABSENT "
                 "from the HLA Ligand Atlas", fontsize=11, fontweight="bold")
    axl.legend(handles=[Patch(facecolor=ABSENT, label="Absent (retained)"),
                        Patch(facecolor=PRESENT, label="Present (exclude)"),
                        Patch(facecolor=POS_C, label="positive control"),
                        Patch(facecolor=NEG_C, label="negative")],
               frameon=False, fontsize=7.5, loc="upper center",
               bbox_to_anchor=(1.0, -0.02 - 1.2 / max(n, 6)), ncol=2)
    fig.text(0.5, -0.03,
             "Exact-sequence lookup. Note the Atlas samples a limited allele set "
             "(A*33 absent), so absence is\nnecessary but not sufficient evidence "
             "of non-self; see the graded atlas-distance analysis.",
             ha="center", fontsize=7.5, color="#555555", style="italic")
    fig.tight_layout(rect=[0, 0.05, 1, 0.95])
    fig.savefig(out, dpi=150, bbox_inches="tight"); plt.close(fig)
    print(f"  wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--outdir", default="module5_figs")
    ap.add_argument("--foreignness-col", default="foreignness_score")
    ap.add_argument("--dissimilarity-col", default="dissimilarity")
    ap.add_argument("--floor", type=float, default=1e-16)
    ap.add_argument("--atlas-hits", default=None,
                    help="file of peptides FOUND in the Atlas (default: none found)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    d = load(args.table)
    print(f"[table] {len(d)} unique peptides "
          f"({int((d._label=='positive').sum())} positive, "
          f"{int((d._label=='negative').sum())} negative)")

    hits = set()
    if args.atlas_hits:
        hits = {l.strip().upper() for l in open(args.atlas_hits) if l.strip()}

    if args.foreignness_col in d.columns:
        col_heatmap(d, args.foreignness_col,
                    os.path.join(args.outdir, "fig_foreignness.png"),
                    "antigen.garnish foreignness (ranked)",
                    "foreignness score (log)", "YlOrRd", args.floor,
                    note="Foreignness is driven by short IEDB alignments; e.g. "
                         "MTFPATWTGAK scores ~1.0 on a 5-residue match.")
    if args.dissimilarity_col in d.columns:
        col_heatmap(d, args.dissimilarity_col,
                    os.path.join(args.outdir, "fig_dissimilarity.png"),
                    "antigen.garnish dissimilarity (ranked)",
                    "dissimilarity (log)", "YlGnBu", args.floor)
    atlas_panel(d, os.path.join(args.outdir, "fig_ligand_atlas.png"), hits)


if __name__ == "__main__":
    main()
