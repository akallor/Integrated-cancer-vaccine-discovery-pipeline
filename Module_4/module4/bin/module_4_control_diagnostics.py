#!/usr/bin/env python3
"""
Module 4 — per-TCR control diagnostics for the sequence-arm predictors
======================================================================

Two views, both computed from the RAW predictor scores (not the within-CDR3
percentile), so you can see exactly where each predictor places the *labelled*
positive/negative controls for each TCR.

(a) Ranking heatmaps — one single-column heatmap per (predictor x TCR).
    Peptides are sorted by that predictor's raw reactivity for that TCR (most
    reactive at top); colour = intensity of the ranking (per-column), each with
    its own colour-bar; the raw score is printed in each cell. Confirmed
    positive controls are marked with a star, confirmed negatives with a ring,
    so a good predictor shows stars at the top and rings at the bottom. The grid
    auto-sizes to however many predictors and TCRs are present, and TCRs are
    split into separate figures by restricting HLA (so the A*02:01 flu panel is
    its own figure).

(b) Bayesian-style ridgelines — for each labelled control, two transparent
    densities answer: "given we KNOW this is a positive/negative control, how
    did the predictor score it?" The light-blue density is the truth (a Beta
    sharply peaked at the label: ~1 for a positive, ~0 for a negative); the
    light-grey density is the predictor's posterior (a Beta centred on its raw
    reactivity). A dividing line at p=0.5 (the median / class boundary) splits
    reactive from non-reactive; the number on the right is P(the predictor
    agrees with the label) = posterior mass on the correct side of 0.5. Rows are
    ranked by raw predicted probability.

Palette: Paul Tol 'vibrant' (colour-blind safe).

Inputs
------
--nettcr   NetTCR-2.2 csv  (peptide,A1..B3,prediction[,percentile_rank])
--pmtnet   pMTnet csv/tsv  (CDR3,Antigen,HLA,Rank)      [delimiter auto-sniffed]
--controls labelled controls: columns  tcr_id,cdr3b,peptide,label[,hla]
           label in {positive,negative} (aliases pos/neg/1/0 accepted)

Usage
-----
  python module4_control_diagnostics.py \
      --nettcr nettcr_predictions_ddbj.csv \
      --pmtnet pmtnet_results/prediction.csv \
      --controls controls_labelled.csv \
      --outdir Module_4/control_diagnostics
"""
from __future__ import annotations
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import beta as beta_dist

# reuse the exact loaders / CDR3-core logic from the concordance script
from module_4_concordance import cdr3_core, load_nettcr, load_pmtnet, within_group_pct

# ------------------------------------------------------------------ palette
TOL = {"blue": "#0077BB", "cyan": "#33BBEE", "teal": "#009988",
       "orange": "#EE7733", "red": "#CC3311", "magenta": "#EE3377", "grey": "#BBBBBB"}
# continuous, low->high intensity through the vibrant hues
TOL_SEQ = LinearSegmentedColormap.from_list(
    "tol_vibrant_seq", ["#EEEEEE", TOL["cyan"], TOL["teal"], TOL["orange"], TOL["red"]])
TRUE_COL = TOL["cyan"]      # light blue  — the known label
PRED_COL = TOL["grey"]      # light grey  — the predictor
STAR = "\u2605"             # positive control
RING = "\u25cb"             # negative control


# ------------------------------------------------------------------ controls
def load_labelled_controls(path: str) -> pd.DataFrame:
    c = pd.read_csv(path, sep=None, engine="python")
    c.columns = [x.strip().lower() for x in c.columns]
    if not {"cdr3b", "peptide", "label"} <= set(c.columns):
        sys.exit(f"[controls] need columns cdr3b,peptide,label (+ optional tcr_id,hla). "
                 f"Got {list(c.columns)}")
    pos = {"positive", "pos", "p", "1", "true", "reactive"}
    c["label"] = c["label"].astype(str).str.strip().str.lower()
    c["is_pos"] = c["label"].isin(pos)
    c["cdr3b_core"] = c["cdr3b"].map(cdr3_core)
    c["peptide"] = c["peptide"].astype(str).str.strip().str.upper()
    if "tcr_id" not in c.columns:
        c["tcr_id"] = c["cdr3b_core"]
    if "hla" not in c.columns:
        c["hla"] = ""
    c["hla"] = c["hla"].astype(str).str.strip()
    if "panel" not in c.columns:
        c["panel"] = ""
    c["panel"] = c["panel"].astype(str).str.strip()
    return c[["tcr_id", "cdr3b_core", "peptide", "is_pos", "hla", "panel"]].drop_duplicates()


# ---------------------------------------------- per-predictor reactivity frames
def predictor_frames(nettcr: pd.DataFrame, pmtnet: pd.DataFrame) -> dict:
    """Return {predictor_name: long df [cdr3b_core, peptide, raw, reactivity]},
    reactivity oriented so HIGHER = more reactive for every predictor.
      NetTCR : raw = prediction (already higher=reactive) -> reactivity = raw
      pMTnet : raw = Rank (lower=reactive)                 -> reactivity = 1 - raw
    pMTnet is collapsed to its best (min) rank per (cdr3b_core, peptide) so each
    TCR-peptide has one value even when several HLAs were scored."""
    frames = {}
    if nettcr is not None and len(nettcr):
        n = nettcr.dropna(subset=["nettcr_score"]).copy()
        n["raw"] = n["nettcr_score"]
        n["reactivity"] = n["nettcr_score"]
        frames["NetTCR-2.2"] = n[["cdr3b_core", "peptide", "raw", "reactivity"]]
    if pmtnet is not None and len(pmtnet):
        p = pmtnet.dropna(subset=["pmtnet_rank"]).copy()
        idx = p.groupby(["cdr3b_core", "peptide"])["pmtnet_rank"].idxmin()
        p = p.loc[idx]
        p["raw"] = p["pmtnet_rank"]
        p["reactivity"] = 1.0 - p["pmtnet_rank"]
        frames["pMTnet"] = p[["cdr3b_core", "peptide", "raw", "reactivity"]]
    return frames


def _tcr_panel_map(controls: pd.DataFrame) -> dict:
    """cdr3b_core -> figure-panel label. Prefer an explicit 'panel' column;
    else fall back to the restricting HLA; else one shared panel."""
    m = {}
    for cdr, g in controls.groupby("cdr3b_core"):
        pan = [p for p in g["panel"].unique() if p]
        if pan:
            m[cdr] = pan[0]
            continue
        hlas = [h for h in g["hla"].unique() if h]
        m[cdr] = hlas[0] if hlas else "all TCRs"
    return m


def _tcr_label_map(controls: pd.DataFrame) -> dict:
    """cdr3b_core -> a short display id (first tcr_id seen)."""
    return {cdr: g["tcr_id"].iloc[0] for cdr, g in controls.groupby("cdr3b_core")}


# ------------------------------------------------------------------ (a) heatmaps
def ranking_heatmaps(frames: dict, controls: pd.DataFrame, outdir: str):
    panel_of = _tcr_panel_map(controls)
    id_of = _tcr_label_map(controls)
    pos_pairs = set(map(tuple, controls.loc[controls.is_pos, ["cdr3b_core", "peptide"]].values))
    neg_pairs = set(map(tuple, controls.loc[~controls.is_pos, ["cdr3b_core", "peptide"]].values))
    preds = list(frames.keys())

    tcrs_present = [c for c in controls["cdr3b_core"].unique()
                    if any((f["cdr3b_core"] == c).any() for f in frames.values())]
    panels = {}
    for c in tcrs_present:
        panels.setdefault(panel_of.get(c, "all TCRs"), []).append(c)

    written = []
    # ONE FIGURE PER (predictor x panel) so each is readable with large fonts
    for panel_name, tcrs in panels.items():
        tcrs = sorted(tcrs, key=lambda c: id_of.get(c, c))
        for pred in preds:
            fr = frames[pred]
            ncol = len(tcrs)
            maxrows = max((int((fr["cdr3b_core"] == c).sum()) for c in tcrs), default=1)
            fig, axes = plt.subplots(1, ncol, squeeze=False,
                                     figsize=(max(4.2, 4.2 * ncol), max(5.0, 0.42 * maxrows + 2.2)),
                                     constrained_layout=True)
            for ci, cdr in enumerate(tcrs):
                ax = axes[0][ci]
                g = fr[fr["cdr3b_core"] == cdr].copy()
                if g.empty:
                    ax.set_axis_off()
                    ax.set_title(f"{id_of.get(cdr, cdr)}\n(no rows)", fontsize=12)
                    continue
                g = g.sort_values("reactivity", ascending=False).reset_index(drop=True)
                col = g["reactivity"].values.astype(float)[:, None]
                vmin, vmax = np.nanmin(col), np.nanmax(col)
                im = ax.imshow(col, aspect="auto", cmap=TOL_SEQ,
                               vmin=vmin, vmax=vmax if vmax > vmin else vmin + 1e-9)
                ax.set_xticks([])
                ax.set_yticks(range(len(g)))
                ylabels = []
                for pep in g["peptide"]:
                    mark = (STAR + " ") if (cdr, pep) in pos_pairs else \
                           (RING + " ") if (cdr, pep) in neg_pairs else "   "
                    ylabels.append(mark + pep)
                ax.set_yticklabels(ylabels, fontsize=10.5)
                for tick, pep in zip(ax.get_yticklabels(), g["peptide"]):
                    if (cdr, pep) in pos_pairs:
                        tick.set_color(TOL["red"]); tick.set_fontweight("bold")
                    elif (cdr, pep) in neg_pairs:
                        tick.set_color(TOL["blue"])
                for yy, val in enumerate(g["raw"].values):
                    ax.text(0, yy, f"{val:.3g}", ha="center", va="center",
                            fontsize=9, color="black")
                ax.set_title(id_of.get(cdr, cdr), fontsize=13, fontweight="bold")
                cb = fig.colorbar(im, ax=ax, fraction=0.5, pad=0.04, aspect=16)
                cb.ax.tick_params(labelsize=8.5)
                cb.set_label("reactivity (raw, oriented \u2191)", fontsize=8.5)
            fig.suptitle(f"{pred}  \u00b7  control ranking by raw score  \u00b7  {panel_name}\n"
                         f"{STAR} positive control    {RING} negative control",
                         fontsize=14, fontweight="bold")
            psafe = pred.replace(".", "").replace("-", "").replace(" ", "")
            nsafe = panel_name.replace("*", "").replace(":", "").replace("/", "_").replace(" ", "_")
            path = os.path.join(outdir, f"ranking_heatmap_{psafe}_{nsafe}.png")
            fig.savefig(path, dpi=150, bbox_inches="tight")
            plt.close(fig)
            written.append(path)
    return written


# ------------------------------------------------------ (b) Bayesian ridgelines
def _beta_pdf(x, mean, kappa):
    mean = min(max(mean, 1e-3), 1 - 1e-3)
    a, b = mean * kappa, (1 - mean) * kappa
    # keep both shape params >= 1 so the density stays finite on [0,1]
    # (a sharp peak near 0/1 otherwise diverges at the boundary)
    a, b = max(a, 1.0), max(b, 1.0)
    return beta_dist.pdf(x, a, b), a, b


def bayesian_ridgelines(frames: dict, controls: pd.DataFrame, outdir: str,
                        kappa_pred: float = 20.0, kappa_true: float = 15.0,
                        boundary: str = "median", scale: str = "raw"):
    """scale='raw'  : predicted density is centred on the raw oriented reactivity
                      (NetTCR probability / 1-pMTnet rank). Shows *calibration* —
                      whether the score magnitude matches a probability.
       scale='rank' : predicted density is centred on the peptide's WITHIN-TCR rank
                      percentile over the full panel (1.0 = ranked most reactive for
                      that TCR). Calibration-free: the blue label target at ~1.0/~0.0
                      is reachable, so blue/grey overlap means the same thing as the
                      P(agree) number — the tool ranked the positive at the top / the
                      negative at the bottom. Use this framing when the audience will
                      read overlap as agreement."""
    panel_of = _tcr_panel_map(controls)
    id_of = _tcr_label_map(controls)
    x = np.linspace(0.004, 0.996, 400)
    xpad = 0.06                                  # axis breathing room so edge peaks aren't clipped
    valcol = "react_pct" if scale == "rank" else "reactivity"

    tcrs_present = [c for c in controls["cdr3b_core"].unique()
                    if any((f["cdr3b_core"] == c).any() for f in frames.values())]
    panels = {}
    for c in tcrs_present:
        panels.setdefault(panel_of.get(c, "all TCRs"), []).append(c)

    written = []
    for pred, fr in frames.items():
        fr = fr.copy()
        # within-TCR rank percentile over the FULL panel (all peptides that TCR was
        # tested against), 1.0 = most reactive for that TCR
        fr["react_pct"] = fr.groupby("cdr3b_core")["reactivity"].transform(within_group_pct)
        d_all = controls.merge(fr, on=["cdr3b_core", "peptide"], how="inner")
        if d_all.empty:
            continue
        d_all = d_all.dropna(subset=[valcol])
        if d_all.empty:
            continue
        # dividing line, in whichever scale is being plotted
        bnd = float(np.median(d_all[valcol])) if boundary == "median" else 0.5

        for panel_name, tcrs in panels.items():
            tcrs_in = [c for c in sorted(tcrs, key=lambda c: id_of.get(c, c))
                       if (d_all["cdr3b_core"] == c).any()]
            if not tcrs_in:
                continue
            ncol = len(tcrs_in)
            maxrows = max(int((d_all["cdr3b_core"] == c).sum()) for c in tcrs_in)
            fig, axes = plt.subplots(1, ncol, squeeze=False, sharex=True,
                                     figsize=(max(4.6, 4.8 * ncol), max(4.0, 0.62 * maxrows + 2.2)))
            ystep = 1.0
            for ci, cdr in enumerate(tcrs_in):
                ax = axes[0][ci]
                g = (d_all[d_all["cdr3b_core"] == cdr]
                     .sort_values(valcol, ascending=False).reset_index(drop=True))
                yticks, yticklabels, ytickcols = [], [], []
                for i, r in g.iterrows():
                    y0 = (maxrows - 1 - i) * ystep         # most reactive at top; baselines aligned
                    tmean = 0.90 if r.is_pos else 0.10
                    td, _, _ = _beta_pdf(x, tmean, kappa_true)
                    pd_, a, b = _beta_pdf(x, r[valcol], kappa_pred)
                    # per-density peak normalisation -> every hump same height, none dominates
                    td = td / td.max() if np.isfinite(td).any() and td.max() > 0 else td
                    pd_ = pd_ / pd_.max() if np.isfinite(pd_).any() and pd_.max() > 0 else pd_
                    h = 0.86 * ystep
                    ax.fill_between(x, y0, y0 + td * h, color=TRUE_COL, alpha=0.45, lw=0)
                    ax.plot(x, y0 + td * h, color=TRUE_COL, lw=0.9, alpha=0.9)
                    ax.fill_between(x, y0, y0 + pd_ * h, color=PRED_COL, alpha=0.5, lw=0)
                    ax.plot(x, y0 + pd_ * h, color="#888888", lw=0.9, alpha=0.9)
                    p_agree = (1 - beta_dist.cdf(bnd, a, b)) if r.is_pos else beta_dist.cdf(bnd, a, b)
                    mark = STAR if r.is_pos else RING
                    yticks.append(y0 + 0.12)
                    yticklabels.append(f"{mark} {r.peptide}")
                    ytickcols.append(TOL["red"] if r.is_pos else TOL["blue"])
                    ax.text(1 + xpad - 0.01, y0 + 0.12, f"{p_agree:0.2f}",
                            ha="right", va="bottom", fontsize=8.5, color="black")
                ax.axvline(bnd, color=TOL["red"], lw=1.5, alpha=0.85)
                ax.set_xlim(-xpad, 1 + xpad)
                ax.set_ylim(-0.2, maxrows * ystep + 0.15)
                ax.set_yticks(yticks)
                ax.set_yticklabels(yticklabels, fontsize=9.5)
                for tick, col, lab in zip(ax.get_yticklabels(), ytickcols, yticklabels):
                    tick.set_color(col)
                    if lab.startswith(STAR):
                        tick.set_fontweight("bold")
                ax.set_title(id_of.get(cdr, cdr), fontsize=12, fontweight="bold")
                ax.tick_params(axis="x", labelsize=9)
            xname = "within-TCR reactivity rank" if scale == "rank" else "P(reactive)"
            bname = "median" if boundary == "median" else "0.5"
            fig.suptitle(f"{pred}  \u00b7  {panel_name}  \u00b7  given the label (blue), "
                         f"how did the predictor score it (grey)?\n"
                         f"scale = {scale}   \u00b7   right of each panel = P(predictor agrees "
                         f"with label)   \u00b7   dividing line at {bname} = {bnd:.2f}",
                         fontsize=12.5, fontweight="bold")
            from matplotlib.patches import Patch
            pred_lab = "predicted (rank pctile)" if scale == "rank" else "predicted (raw score)"
            axes[0][-1].legend(handles=[Patch(facecolor=TRUE_COL, alpha=0.45, label="true (known label)"),
                                        Patch(facecolor=PRED_COL, alpha=0.5, label=pred_lab)],
                               loc="lower right", fontsize=8.5, frameon=False)
            fig.supxlabel(xname, fontsize=11)
            fig.tight_layout(rect=[0, 0.01, 1, 0.96])
            psafe = pred.replace(".", "").replace("-", "").replace(" ", "")
            nsafe = panel_name.replace("*", "").replace(":", "").replace("/", "_").replace(" ", "_")
            path = os.path.join(outdir, f"bayes_ridgeline_{psafe}_{nsafe}_{scale}.png")
            fig.savefig(path, dpi=150, bbox_inches="tight")
            plt.close(fig)
            written.append(path)
    return written


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nettcr")
    ap.add_argument("--pmtnet")
    ap.add_argument("--controls", required=True)
    ap.add_argument("--outdir", default="module4_control_diagnostics")
    ap.add_argument("--kappa-pred", type=float, default=20.0,
                    help="concentration of the predictor's Beta posterior (higher = tighter)")
    ap.add_argument("--boundary", choices=["median", "half"], default="median",
                    help="ridgeline dividing line: 'median' predicted value (adaptive, "
                         "recommended for uncalibrated raw scores) or a hard 'half' (0.5)")
    ap.add_argument("--scale", choices=["raw", "rank", "both"], default="raw",
                    help="ridgeline x-axis: 'raw' oriented score (shows calibration), "
                         "'rank' within-TCR reactivity percentile (calibration-free; overlap "
                         "then means the tool ranked the positive top / negative bottom), or "
                         "'both' to emit each")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    nettcr = load_nettcr(args.nettcr) if args.nettcr else None
    pmtnet = load_pmtnet(args.pmtnet) if args.pmtnet else None
    if nettcr is None and pmtnet is None:
        sys.exit("give at least one of --nettcr / --pmtnet")
    controls = load_labelled_controls(args.controls)
    frames = predictor_frames(nettcr, pmtnet)
    if not frames:
        sys.exit("no predictor rows loaded")

    a_paths = ranking_heatmaps(frames, controls, args.outdir)
    scales = ["raw", "rank"] if args.scale == "both" else [args.scale]
    b_paths = []
    for sc in scales:
        b_paths += bayesian_ridgelines(frames, controls, args.outdir,
                                       kappa_pred=args.kappa_pred, boundary=args.boundary, scale=sc)

    print(f"predictors: {', '.join(frames)}")
    print(f"TCRs (controls): {controls['cdr3b_core'].nunique()} | "
          f"labelled pairs: {len(controls)} "
          f"(pos {int(controls.is_pos.sum())}, neg {int((~controls.is_pos).sum())})")
    print("(a) ranking heatmaps:")
    for p in a_paths:
        print("   ", p)
    print("(b) Bayesian ridgelines:")
    for p in b_paths:
        print("   ", p)


if __name__ == "__main__":
    main()
