#!/usr/bin/env python3
"""
Module 4 sequence arm: how each tool separates the labelled controls
=====================================================================

Replaces `run_plot_diagnostics.sh`, which called a `module_4_control_diagnostics.py`
that was NOT among the uploaded scripts. The CLI is the one that wrapper passed --
--nettcr, --pmtnet, --controls, --outdir, --scale -- so the original can be dropped in
via `--diagnostics_script` without touching the process.

The question this answers is the deck's own: does either sequence-arm tool put the
known-reactive controls above the known-non-reactive ones? Per the deck (slides 11 and
18) the answer is yes for the influenza control GILGFVFTL and inconclusive for the
non-canonical antigens, which are out of distribution for both predictors' training
sets. So the figures are built to make that distinction visible rather than to hide it:
canonical and non-canonical controls are drawn as separate groups, and the summary
reports AUC per group, never one pooled number.

Outputs (in --outdir)
  fig_controls_<scale>.png        per tool, positives vs negatives, strip + box
  fig_control_separation.png      AUC per tool per control group, with n beside it
  control_diagnostics.tsv         the per-pair table, labels joined on
  control_separation.tsv          AUC / medians / n per tool per group
  control_diagnostics.summary

--scale raw         plot the tools' own score axes (not comparable between tools)
--scale percentile  plot within-clonotype percentiles (comparable, the arm's scale)
--scale both        both, as the wrapper asked for

AUC here is the Mann-Whitney statistic: the probability that a random positive outranks
a random negative. It is reported with n_pos and n_neg beside it because an AUC over
three positives and one negative is a coin flip with decoration, and this panel is small
by construction -- the deck's panel is 3 reactive and 18 non-reactive peptides.
"""
from __future__ import annotations
import argparse
import os
import sys

import numpy as np
import pandas as pd

from m4_seq_common import (ensure_parent, norm_allele, pick, read_table,
                           within_clonotype_percentile, write_summary)

OI = {"blue": "#0072B2", "vermillion": "#D55E00", "green": "#009E73",
      "orange": "#E69F00", "purple": "#CC79A7", "grey": "#999999"}
TOOL_COL = {"nettcr": OI["blue"], "pmtnet": OI["vermillion"]}
POS_COL, NEG_COL = OI["green"], OI["purple"]

POSITIVE = {"positive", "pos", "positive_control", "reactive", "cognate", "1", "true"}
NEGATIVE = {"negative", "neg", "negative_control", "non-reactive", "nonreactive",
            "non_reactive", "0", "false"}


def load_tool(path, tool):
    """Same loader as m4_concordance.py: emit a reactivity-oriented `score`."""
    df = read_table(path)
    cols = list(df.columns)
    tcr = pick(cols, "tcr_id", "TCR", "clonotype", "cdr3b", "CDR3b", "CDR3B", contains="cdr3")
    pep = pick(cols, "peptide", "Antigen", "epitope", contains="peptide")
    hla = pick(cols, "allele", "HLA", "mhc", contains="hla")
    if tcr is None or pep is None:
        raise SystemExit("[m4_control_diagnostics] %s: need a clonotype and a peptide "
                         "column; found %s" % (os.path.basename(path), cols))
    if tool == "nettcr":
        sc, flip = pick(cols, "nettcr_score", "prediction", "score", "pred",
                        contains="score"), False
    else:
        sc = pick(cols, "pmtnet_score")
        flip = False
        if sc is None:
            sc = pick(cols, "pmtnet_rank", "Rank", "rank", contains="rank")
            flip = True   # pMTnet rank is lower = more reactive
    if sc is None:
        raise SystemExit("[m4_control_diagnostics] %s: no %s score column; found %s"
                         % (os.path.basename(path), tool, cols))
    out = pd.DataFrame({
        "tcr_id": df[tcr].astype(str).str.strip(),
        "peptide": df[pep].astype(str).str.strip().str.upper(),
        "allele": (df[hla].map(norm_allele) if hla else ""),
        "raw": pd.to_numeric(df[sc], errors="coerce"),
    })
    out["score"] = -out["raw"] if flip else out["raw"]
    out["tool"] = tool
    return out.dropna(subset=["score"])


def load_controls(path):
    """controls_labelled.csv -> peptide (+ optional clonotype) -> label / group."""
    df = read_table(path)
    cols = list(df.columns)
    pep = pick(cols, "peptide", "Antigen", "epitope", contains="peptide")
    lab = pick(cols, "label", "control", "truth", "class", "status", contains="label")
    if pep is None or lab is None:
        raise SystemExit("[m4_control_diagnostics] %s: need a peptide column and a "
                         "label column; found %s" % (os.path.basename(path), cols))
    tcr = pick(cols, "tcr_id", "TCR", "clonotype", contains="cdr3")
    grp = pick(cols, "group", "antigen_class", "category", contains="canon")

    raw = df[lab].astype(str).str.strip().str.lower()
    truth = np.where(raw.isin(POSITIVE), "positive",
                     np.where(raw.isin(NEGATIVE), "negative", "unlabelled"))
    unknown = sorted(set(raw[truth == "unlabelled"]))
    if unknown:
        print("[m4_control_diagnostics] labels not recognised as positive or negative, "
              "dropped: %s" % unknown, file=sys.stderr)

    out = pd.DataFrame({
        "peptide": df[pep].astype(str).str.strip().str.upper(),
        "truth": truth,
        "control_group": (df[grp].astype(str).str.strip().str.lower()
                          if grp else "control"),
    })
    if tcr:
        out["tcr_id"] = df[tcr].astype(str).str.strip()
    return out[out["truth"] != "unlabelled"]


def auc(pos, neg):
    """Mann-Whitney AUC with ties counted as half. NaN when either side is empty."""
    pos = np.asarray(pos, dtype=float)
    neg = np.asarray(neg, dtype=float)
    pos = pos[np.isfinite(pos)]
    neg = neg[np.isfinite(neg)]
    if pos.size == 0 or neg.size == 0:
        return np.nan
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return float((gt + 0.5 * eq) / (pos.size * neg.size))


def fig_controls(df, value_col, scale, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tools = [t for t in ("nettcr", "pmtnet") if df[df["tool"] == t][value_col].notna().any()]
    if not tools:
        print("[m4_control_diagnostics] nothing to plot on the %s scale" % scale,
              file=sys.stderr)
        return False
    groups = sorted(df["control_group"].unique())
    fig, axes = plt.subplots(1, len(tools), figsize=(4.6 * len(tools), 4.0), squeeze=False)
    rng = np.random.default_rng(0)
    for ax, tool in zip(axes[0], tools):
        d = df[df["tool"] == tool]
        xticks, xlabels = [], []
        for gi, g in enumerate(groups):
            for ti, (truth, col) in enumerate((("positive", POS_COL),
                                               ("negative", NEG_COL))):
                v = d[(d["control_group"] == g) & (d["truth"] == truth)][value_col]
                v = v[np.isfinite(v)]
                x = gi * 2.6 + ti
                xticks.append(x)
                xlabels.append("%s\n%s (n=%d)" % (g, truth, len(v)))
                if len(v) == 0:
                    continue
                ax.scatter(x + rng.uniform(-.13, .13, len(v)), v, s=26, color=col,
                           alpha=.85, edgecolor="white", linewidth=.5, zorder=3)
                if len(v) >= 3:
                    ax.boxplot([v], positions=[x], widths=.52, showfliers=False,
                               medianprops=dict(color="black", linewidth=1.4))
        ax.set_xticks(xticks)
        ax.set_xticklabels(xlabels, fontsize=7)
        ax.set_title(tool, fontsize=10, color=TOOL_COL[tool])
        ax.set_ylabel("within-clonotype percentile" if scale == "percentile"
                      else "%s score (higher = more reactive)" % tool, fontsize=8)
        if scale == "percentile":
            ax.set_ylim(-3, 103)
            ax.axhline(50, color=OI["grey"], linestyle=":", linewidth=1)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.suptitle("Labelled controls on the %s scale" % scale, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    ensure_parent(path)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


def fig_separation(sep, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = sep[sep["auc"].notna()]
    if d.empty:
        print("[m4_control_diagnostics] no group has both a positive and a negative; "
              "skipping the separation figure", file=sys.stderr)
        return False
    labels = ["%s\n%s / %s" % (r.control_group, r.scale, r.tool) for r in d.itertuples()]
    y = np.arange(len(d))
    fig, ax = plt.subplots(figsize=(6.6, 1.1 + 0.42 * len(d)))
    ax.barh(y, d["auc"], color=[TOOL_COL[t] for t in d["tool"]], height=.66)
    ax.axvline(0.5, color=OI["grey"], linestyle="--", linewidth=1.2)
    ax.text(0.5, -0.9, " 0.5 = no separation", fontsize=7, color=OI["grey"])
    for yi, r in zip(y, d.itertuples()):
        ax.text(min(r.auc + .015, .98), yi, "n=%d/%d" % (r.n_pos, r.n_neg),
                va="center", fontsize=7)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlim(0, 1.06)
    ax.set_xlabel("AUC: P(a random positive outranks a random negative)")
    ax.set_title("Control separation per tool and control group", fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    ensure_parent(path)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


def main():
    ap = argparse.ArgumentParser(
        description="Control diagnostics for the Module 4 sequence arm")
    ap.add_argument("--nettcr", required=True)
    ap.add_argument("--pmtnet", required=True)
    ap.add_argument("--controls", required=True,
                    help="labelled controls: peptide + label (+ optional tcr_id, group)")
    ap.add_argument("--outdir", default="control_diagnostics")
    ap.add_argument("--scale", default="both", choices=["raw", "percentile", "both"])
    ap.add_argument("--group-col", default="tcr_id")
    ap.add_argument("--min-peptides", type=int, default=3)
    ap.add_argument("--summary")
    a = ap.parse_args()

    tools = pd.concat([load_tool(a.nettcr, "nettcr"), load_tool(a.pmtnet, "pmtnet")],
                      ignore_index=True)
    ctl = load_controls(a.controls)

    # percentile is computed per tool over that tool's WHOLE panel, before the controls
    # are subset out -- a percentile over the controls alone would be meaningless
    tools["percentile"] = np.nan
    for tool in ("nettcr", "pmtnet"):
        m = tools["tool"] == tool
        tools.loc[m, "percentile"] = within_clonotype_percentile(
            tools[m], a.group_col, "score", higher_is_better=True,
            min_peptides=a.min_peptides).to_numpy()

    on = ["peptide", "tcr_id"] if "tcr_id" in ctl.columns else ["peptide"]
    df = tools.merge(ctl, on=on, how="inner")
    if df.empty:
        raise SystemExit("[m4_control_diagnostics] no scored pair matched a control on "
                         "%s; check the peptide spelling in %s"
                         % (on, os.path.basename(a.controls)))
    missed = set(ctl["peptide"]) - set(df["peptide"])
    if missed:
        print("[m4_control_diagnostics] controls with no prediction: %s" % sorted(missed),
              file=sys.stderr)

    os.makedirs(a.outdir, exist_ok=True)
    df.sort_values(["tool", "control_group", "truth", "score"],
                   ascending=[True, True, True, False]).to_csv(
        os.path.join(a.outdir, "control_diagnostics.tsv"), sep="\t", index=False)

    scales = ["raw", "percentile"] if a.scale == "both" else [a.scale]
    col_of = {"raw": "score", "percentile": "percentile"}
    rows = []
    for scale in scales:
        v = col_of[scale]
        for tool in ("nettcr", "pmtnet"):
            for g, d in df[df["tool"] == tool].groupby("control_group", dropna=False):
                pos = d[d["truth"] == "positive"][v]
                neg = d[d["truth"] == "negative"][v]
                rows.append({
                    "scale": scale, "tool": tool, "control_group": g,
                    "n_pos": int(pos.notna().sum()), "n_neg": int(neg.notna().sum()),
                    "median_pos": float(pos.median()) if pos.notna().any() else np.nan,
                    "median_neg": float(neg.median()) if neg.notna().any() else np.nan,
                    "auc": auc(pos, neg),
                })
    sep = pd.DataFrame(rows)
    sep.to_csv(os.path.join(a.outdir, "control_separation.tsv"), sep="\t", index=False)

    made = []
    for scale in scales:
        if fig_controls(df, col_of[scale], scale,
                        os.path.join(a.outdir, "fig_controls_%s.png" % scale)):
            made.append("fig_controls_%s.png" % scale)
    if fig_separation(sep, os.path.join(a.outdir, "fig_control_separation.png")):
        made.append("fig_control_separation.png")

    best = sep.dropna(subset=["auc"]).sort_values("auc", ascending=False)
    extra = ("%d control pair(s) scored; %s; figures: %s"
             % (len(df),
                ("best separation AUC=%.2f (%s, %s, %s scale, n=%d/%d)"
                 % (best.iloc[0].auc, best.iloc[0].tool, best.iloc[0].control_group,
                    best.iloc[0].scale, best.iloc[0].n_pos, best.iloc[0].n_neg))
                if len(best) else "no group has both a positive and a negative, so no AUC",
                ", ".join(made) if made else "none"))
    write_summary(a.summary or os.path.join(a.outdir, "control_diagnostics.summary"),
                  "Control diagnostics", os.path.basename(__file__), len(df), extra)
    print("[m4_control_diagnostics] %s" % extra)


if __name__ == "__main__":
    main()
