#!/usr/bin/env python3
"""
Module 4 sequence arm: cross-tool concordance between NetTCR-2.2 and pMTnet
===========================================================================

Replaces `run_module_4_concordance_v2.sh`, which called a `module_4_concordance_v2.py`
that was NOT among the uploaded scripts. The CLI here is deliberately the one that
wrapper passed -- --nettcr, --pmtnet, --outdir, --collapse-hla, --expected-hla -- so the
original script can be dropped in via `--concordance_script` without touching the
process. What the figures show is taken from the Aureon meeting 4 deck (29/09/2026),
slides 5-18, which names four sequence-arm diagnostics:

  fig_nettcr_ranking.png      NetTCR-2.2 raw-score ranking, one panel per clonotype
  fig_pmtnet_ranking.png      pMTnet raw-score ranking, one panel per clonotype
  fig_concordance_heatmap.png cross-tool concordance, clonotype x peptide
  fig_rank_agreement.png      rank-anchored agreement density, one curve per tool
  concordance.tsv             the per-pair table behind all four
  concordance_summary.tsv     one row per clonotype: n, Spearman rho, top-k overlap

Orientation
-----------
The two tools do not point the same way. NetTCR returns a probability (higher = more
reactive); pMTnet returns a percentile rank against 10,000 random TCRs where LOWER is
more reactive. Everything below works on a reactivity-oriented score: NetTCR's as given,
pMTnet's negated. That sign flip is the single most common way to get this plot
backwards, so it is applied in one place (`oriented_score`) and recorded in the output
table's `orientation` column.

Concordance is measured WITHIN a clonotype, never across clonotypes. Raw scores from
both tools carry a per-TCR offset, so a pooled correlation mostly measures which TCRs
are easy, not whether the tools agree about peptides. Spearman rho over a clonotype's
peptide panel is the honest statistic, and it is reported with the panel size beside it
because rho over three peptides is not evidence.

Nothing here makes a reactivity call. Concordance says the tools agree, not that they
are right -- and per the deck both arms are inconclusive for non-canonical antigens.
"""
from __future__ import annotations
import argparse
import os
import sys

import numpy as np
import pandas as pd

from m4_seq_common import (ensure_parent, norm_allele, pick, read_table,
                           within_clonotype_percentile, write_summary)

# Okabe-Ito, colour-blind safe; NetTCR and pMTnet keep these colours in every figure
OI = {"blue": "#0072B2", "vermillion": "#D55E00", "green": "#009E73",
      "orange": "#E69F00", "purple": "#CC79A7", "grey": "#999999"}
TOOL_COL = {"nettcr": OI["blue"], "pmtnet": OI["vermillion"]}


def load_tool(path, tool):
    """Read either an m4_<tool>_predict.py TSV or the tool's own raw output, and return
    tcr_id / peptide / allele / score, with `score` oriented so higher = more reactive."""
    df = read_table(path)
    cols = list(df.columns)

    tcr = pick(cols, "tcr_id", "TCR", "clonotype", "cdr3b", "CDR3b", "CDR3B", contains="cdr3")
    pep = pick(cols, "peptide", "Antigen", "epitope", contains="peptide")
    hla = pick(cols, "allele", "HLA", "mhc", contains="hla")
    if tcr is None or pep is None:
        raise SystemExit(
            "[m4_concordance] %s: need a clonotype column and a peptide column; found %s"
            % (os.path.basename(path), cols))

    if tool == "nettcr":
        sc = pick(cols, "nettcr_score", "prediction", "score", "pred", contains="score")
        orientation = "as given (higher = more reactive)"
        flip = False
    else:
        # pMTnet's own output calls it Rank; our wrapper already negates it into
        # pmtnet_score, so prefer that and only fall back to the raw rank.
        sc = pick(cols, "pmtnet_score")
        if sc is not None:
            orientation = "pmtnet_score (already negated by m4_pmtnet_predict.py)"
            flip = False
        else:
            sc = pick(cols, "pmtnet_rank", "Rank", "rank", contains="rank")
            orientation = "-Rank (pMTnet rank is lower = more reactive)"
            flip = True
    if sc is None:
        raise SystemExit(
            "[m4_concordance] %s: no %s score column; found %s"
            % (os.path.basename(path), tool, cols))

    out = pd.DataFrame({
        "tcr_id": df[tcr].astype(str).str.strip(),
        "peptide": df[pep].astype(str).str.strip().str.upper(),
        "allele": (df[hla].map(norm_allele) if hla else ""),
        "raw": pd.to_numeric(df[sc], errors="coerce"),
    })
    out["score"] = -out["raw"] if flip else out["raw"]
    out["orientation"] = orientation
    out["source_col"] = sc
    return out.dropna(subset=["score"])


def collapse_hla(df, how, expected):
    """One row per (clonotype, peptide). Both tools are run per allele, so a pair can
    appear several times; `best` keeps the most reactive allele, `mean` averages, and
    `none` leaves the allele in the key."""
    if expected:
        want = {norm_allele(a) for a in expected}
        seen = set(df["allele"].dropna()) - {""}
        unexpected = seen - want
        if unexpected:
            print("[m4_concordance] alleles outside --expected-hla, kept but flagged: %s"
                  % sorted(unexpected), file=sys.stderr)
        df = df.assign(allele_expected=df["allele"].isin(want))
    else:
        df = df.assign(allele_expected=True)

    if how == "none":
        df["pair_id"] = df["tcr_id"] + "|" + df["peptide"] + "|" + df["allele"]
        return df
    g = df.groupby(["tcr_id", "peptide"], dropna=False)
    if how == "best":
        idx = g["score"].idxmax()
        out = df.loc[idx].copy()
        out["n_alleles"] = g["score"].size().reindex(
            pd.MultiIndex.from_frame(out[["tcr_id", "peptide"]])).to_numpy()
    else:  # mean
        out = g.agg(score=("score", "mean"), raw=("raw", "mean"),
                    allele=("allele", lambda s: ",".join(sorted(set(s)))),
                    allele_expected=("allele_expected", "all"),
                    orientation=("orientation", "first"),
                    source_col=("source_col", "first"),
                    n_alleles=("score", "size")).reset_index()
    out["pair_id"] = out["tcr_id"] + "|" + out["peptide"]
    return out


def spearman(a, b):
    """Spearman rho with average ranks, no scipy. NaN when fewer than 3 finite pairs or
    either side is constant (rho is undefined, not zero)."""
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3:
        return np.nan
    ra = pd.Series(a[m]).rank(method="average").to_numpy()
    rb = pd.Series(b[m]).rank(method="average").to_numpy()
    if ra.std() == 0 or rb.std() == 0:
        return np.nan
    return float(np.corrcoef(ra, rb)[0, 1])


def topk_overlap(df, k):
    """Fraction of each tool's top-k peptides that the other also ranks top-k."""
    if len(df) < k:
        return np.nan
    a = set(df.nlargest(k, "nettcr_score")["peptide"])
    b = set(df.nlargest(k, "pmtnet_score")["peptide"])
    return len(a & b) / float(k)


# --------------------------------------------------------------------------- #
# figures
# --------------------------------------------------------------------------- #
def fig_tool_ranking(df, tool, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    col = "%s_score" % tool
    sub = df.dropna(subset=[col])
    if sub.empty:
        print("[m4_concordance] no %s scores; skipping %s" % (tool, os.path.basename(path)),
              file=sys.stderr)
        return False
    groups = sorted(sub["tcr_id"].unique())
    ncol = min(3, len(groups))
    nrow = int(np.ceil(len(groups) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 2.9 * nrow), squeeze=False)
    for ax, g in zip(axes.ravel(), groups):
        d = sub[sub["tcr_id"] == g].sort_values(col, ascending=True)
        y = np.arange(len(d))
        ax.barh(y, d[col], color=TOOL_COL[tool], height=0.72)
        ax.set_yticks(y)
        ax.set_yticklabels(d["peptide"], fontsize=7, family="monospace")
        ax.set_title(g, fontsize=9)
        ax.set_xlabel("%s score (higher = more reactive)" % tool, fontsize=7)
        ax.tick_params(axis="x", labelsize=7)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    for ax in axes.ravel()[len(groups):]:
        ax.set_visible(False)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    ensure_parent(path)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


def fig_concordance_heatmap(df, path):
    """Clonotype x peptide, cell = mean of the two within-clonotype percentiles, cells
    where the tools disagree by more than 50 percentile points hatched."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    both = df.dropna(subset=["nettcr_percentile", "pmtnet_percentile"])
    if both.empty:
        print("[m4_concordance] no pair scored by both tools; skipping heatmap",
              file=sys.stderr)
        return False
    mean = both.pivot_table(index="tcr_id", columns="peptide", values="percentile_mean")
    delta = both.pivot_table(index="tcr_id", columns="peptide", values="percentile_delta")

    fig, ax = plt.subplots(figsize=(1.0 + 0.55 * mean.shape[1], 1.2 + 0.45 * mean.shape[0]))
    im = ax.imshow(mean.to_numpy(), cmap="viridis", vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(range(mean.shape[1]))
    ax.set_xticklabels(mean.columns, rotation=90, fontsize=7, family="monospace")
    ax.set_yticks(range(mean.shape[0]))
    ax.set_yticklabels(mean.index, fontsize=8)
    for i in range(mean.shape[0]):
        for j in range(mean.shape[1]):
            d = delta.to_numpy()[i, j]
            if np.isfinite(d) and d > 50:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           hatch="///", edgecolor="white", linewidth=0))
    cb = fig.colorbar(im, ax=ax, fraction=0.03)
    cb.set_label("mean within-clonotype percentile", fontsize=8)
    ax.set_title("NetTCR-2.2 / pMTnet concordance\nhatched: the tools differ by >50 "
                 "percentile points", fontsize=10)
    fig.tight_layout()
    ensure_parent(path)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


def fig_rank_agreement(df, path, bw=8.0):
    """Rank-anchored agreement: for each pair, where the OTHER tool puts a peptide that
    this tool ranks top. One density per tool, drawn as a Gaussian-kernel curve over the
    0-100 percentile axis. A tool whose top calls the other also ranks high piles up on
    the right; agreement no better than chance is flat."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    both = df.dropna(subset=["nettcr_percentile", "pmtnet_percentile"])
    if len(both) < 3:
        print("[m4_concordance] fewer than 3 pairs scored by both tools; skipping "
              "agreement density", file=sys.stderr)
        return False
    grid = np.linspace(0, 100, 201)
    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    drew = False
    for tool, other in (("nettcr", "pmtnet"), ("pmtnet", "nettcr")):
        anchor = both[both["%s_percentile" % tool] >= 75.0]
        vals = anchor["%s_percentile" % other].to_numpy(dtype=float)
        vals = vals[np.isfinite(vals)]
        if vals.size == 0:
            continue
        dens = np.exp(-0.5 * ((grid[:, None] - vals[None, :]) / bw) ** 2).sum(axis=1)
        dens /= (vals.size * bw * np.sqrt(2 * np.pi))
        ax.plot(grid, dens, color=TOOL_COL[tool], linewidth=2,
                label="%s top quartile (n=%d) -> %s percentile" % (tool, vals.size, other))
        ax.fill_between(grid, dens, color=TOOL_COL[tool], alpha=0.15)
        drew = True
    if not drew:
        plt.close(fig)
        print("[m4_concordance] no clonotype has a scored top quartile; skipping "
              "agreement density", file=sys.stderr)
        return False
    ax.axhline(1 / 100.0, color=OI["grey"], linestyle=":", linewidth=1)
    ax.text(2, 1 / 100.0, " uniform (no agreement)", fontsize=7, va="bottom",
            color=OI["grey"])
    ax.set_xlabel("within-clonotype percentile assigned by the other tool")
    ax.set_ylabel("density")
    ax.set_xlim(0, 100)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=7, frameon=False)
    ax.set_title("Rank-anchored agreement between NetTCR-2.2 and pMTnet", fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    ensure_parent(path)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return True


def main():
    ap = argparse.ArgumentParser(
        description="Cross-tool concordance between NetTCR-2.2 and pMTnet "
                    "(Module 4 sequence arm)")
    ap.add_argument("--nettcr", required=True,
                    help="m4_nettcr_predict.py output, or NetTCR's own predictions CSV")
    ap.add_argument("--pmtnet", required=True,
                    help="m4_pmtnet_predict.py output, or pMTnet's prediction.csv")
    ap.add_argument("--outdir", default="concordance_out")
    ap.add_argument("--collapse-hla", default="best", choices=["best", "mean", "none"],
                    help="how to reduce a (clonotype, peptide) scored under several "
                         "alleles (default best = most reactive allele)")
    ap.add_argument("--expected-hla", nargs="*", default=[],
                    help="alleles the panel is supposed to use; anything else is kept "
                         "but flagged in allele_expected and on stderr")
    ap.add_argument("--group-col", default="tcr_id",
                    help="what a clonotype is for the within-group percentile")
    ap.add_argument("--min-peptides", type=int, default=3,
                    help="fewest scored peptides a clonotype needs for a percentile "
                         "(default 3; below this the percentile is NA)")
    ap.add_argument("--topk", type=int, default=2,
                    help="k for the per-clonotype top-k overlap (default 2, the deck's "
                         "2 positive + 2 negative controls)")
    ap.add_argument("--summary", help="output .summary (default: <outdir>/concordance.summary)")
    a = ap.parse_args()

    nt = collapse_hla(load_tool(a.nettcr, "nettcr"), a.collapse_hla, a.expected_hla)
    pm = collapse_hla(load_tool(a.pmtnet, "pmtnet"), a.collapse_hla, a.expected_hla)

    keys = ["pair_id", "tcr_id", "peptide"] + (["allele"] if a.collapse_hla == "none" else [])
    nt = nt.rename(columns={"score": "nettcr_score", "raw": "nettcr_raw",
                            "orientation": "nettcr_orientation"})
    pm = pm.rename(columns={"score": "pmtnet_score", "raw": "pmtnet_raw",
                            "orientation": "pmtnet_orientation"})
    df = nt[keys + ["nettcr_score", "nettcr_raw", "nettcr_orientation"]].merge(
        pm[keys + ["pmtnet_score", "pmtnet_raw", "pmtnet_orientation"]],
        on=keys, how="outer")

    for tool in ("nettcr", "pmtnet"):
        df["%s_percentile" % tool] = within_clonotype_percentile(
            df, a.group_col, "%s_score" % tool, higher_is_better=True,
            min_peptides=a.min_peptides)
    df["percentile_mean"] = df[["nettcr_percentile", "pmtnet_percentile"]].mean(
        axis=1, skipna=True)
    df["percentile_delta"] = (df["nettcr_percentile"] - df["pmtnet_percentile"]).abs()
    df["scored_by"] = (df["nettcr_score"].notna().map({True: "nettcr", False: ""})
                       + np.where(df[["nettcr_score", "pmtnet_score"]].notna().all(axis=1),
                                  "+", "")
                       + df["pmtnet_score"].notna().map({True: "pmtnet", False: ""}))

    os.makedirs(a.outdir, exist_ok=True)
    tsv = os.path.join(a.outdir, "concordance.tsv")
    df.sort_values([a.group_col, "percentile_mean"],
                   ascending=[True, False]).to_csv(tsv, sep="\t", index=False)

    rows = []
    for g, d in df.groupby(a.group_col, dropna=False):
        both = d.dropna(subset=["nettcr_score", "pmtnet_score"])
        rows.append({
            a.group_col: g,
            "n_peptides": int(len(d)),
            "n_scored_by_both": int(len(both)),
            "spearman_rho": spearman(both["nettcr_score"].to_numpy(dtype=float),
                                     both["pmtnet_score"].to_numpy(dtype=float)),
            "top%d_overlap" % a.topk: topk_overlap(both, a.topk),
            "median_percentile_delta": float(d["percentile_delta"].median(skipna=True))
            if d["percentile_delta"].notna().any() else np.nan,
            "percentile_reliable": bool(len(both) >= a.min_peptides),
        })
    summary = pd.DataFrame(rows)
    summary_tsv = os.path.join(a.outdir, "concordance_summary.tsv")
    summary.to_csv(summary_tsv, sep="\t", index=False)

    made = []
    for tool, title in (("nettcr", "NetTCR-2.2 raw-score ranking per clonotype"),
                        ("pmtnet", "pMTnet raw-score ranking per clonotype "
                                   "(plotted as -Rank: higher = more reactive)")):
        if fig_tool_ranking(df, tool, os.path.join(a.outdir, "fig_%s_ranking.png" % tool),
                            title):
            made.append("fig_%s_ranking.png" % tool)
    if fig_concordance_heatmap(df, os.path.join(a.outdir, "fig_concordance_heatmap.png")):
        made.append("fig_concordance_heatmap.png")
    if fig_rank_agreement(df, os.path.join(a.outdir, "fig_rank_agreement.png")):
        made.append("fig_rank_agreement.png")

    rho = summary["spearman_rho"].dropna()
    extra = ("%d clonotype(s), %d pair(s) scored by both; median Spearman rho=%s; "
             "figures: %s"
             % (len(summary), int(summary["n_scored_by_both"].sum()),
                ("%.3f" % rho.median()) if len(rho) else "NA (needs 3+ shared peptides)",
                ", ".join(made) if made else "none"))
    write_summary(a.summary or os.path.join(a.outdir, "concordance.summary"),
                  "Concordance", os.path.basename(__file__), len(df), extra)
    print("[m4_concordance] %s" % extra)


if __name__ == "__main__":
    main()
