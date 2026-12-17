#!/usr/bin/env python3
"""
Module 4 — sequence-arm concordance: NetTCR-2.2  vs  pMTnet
===========================================================

Goal
----
Bring two TCR-reactivity predictors onto ONE within-CDR3 reactivity scale so
that what matters is a peptide's RANK relative to the other peptides tested
against the SAME TCR, not each tool's raw (incomparable) score.

Why harmonise, and the two asymmetries you must respect
-------------------------------------------------------
  * NetTCR-2.2 : paired-alpha/beta CNN, HLA-agnostic. Output = probability in
                 [0,1]; HIGHER  = more reactive.
  * pMTnet     : CDR3-beta + peptide + HLA (LSTM+AE). Output = percentile
                 `Rank` against a 10k random-TCR background; LOWER = more
                 reactive. `Rank_nr` is just the integer ordering.
  They differ in (i) direction, (ii) scale, (iii) inputs (paired vs beta-only,
  HLA-blind vs HLA-restricted). Comparing raw numbers is meaningless; comparing
  WITHIN-TCR ranks is the correct move.

Reactivity convention used everywhere below
-------------------------------------------
  reactivity_pct in [0,1], computed *within each CDR3-beta group*, 1.0 = the
  most reactive peptide that TCR was tested against.
    NetTCR : reactivity_pct = rank of `prediction`   ascending  (hi prob -> hi pct)
    pMTnet : reactivity_pct = rank of (-`Rank`)       (lo rank  -> hi pct)

Controls
--------
Cognate (positive-control, "pc") pairs default to the three JPST003393
reactive pairs; every other peptide scored against that TCR is a negative
("nc"). Override with --controls <tsv> (columns: cdr3b, peptide[, label]).

CDR3-beta matching
------------------
NetTCR reports IMGT-trimmed CDR3 loops (no leading C / trailing F,W); pMTnet
reports the full CDR3. Both are reduced to a common CORE (strip one leading C
and one trailing F/W) for the join.

Outputs (all under --outdir)
----------------------------
  merged_harmonized.tsv        master per-(cdr3, peptide[, hla]) table
  intra_tool_summary.tsv       cognate rank / per-TCR AUC, per tool
  inter_tool_summary.tsv       Spearman + agreement cross-tab, per TCR
  concordance_heatmap.png      within-CDR3 reactivity, both tools, cognate starred
  reactive_venn.png            2-set Venn of "reactive-called" (cdr3,peptide) pairs
  per_tcr_rank_dotplot.png     cognate vs negatives, both tools, per TCR
  console log                  headline numbers

Usage
-----
  python module4_concordance.py \
      --nettcr nettcr_predictions_ddbj.csv \
      --pmtnet pmtnet_results/pmtnet_predictions_w_rank.tsv \
      --outdir module4_concordance_out \
      --reactive-threshold 0.5           # top-half within CDR3 = "reactive"
"""
from __future__ import annotations
import argparse, os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

# ------------------------------------------------------------------ defaults
DEFAULT_CONTROLS = [   # (cdr3b_full, peptide) — the three JPST003393 cognate pairs
    ("CASSPPSTDTQYF",     "MTFPATWTGAK"),   # TCR1  TRAV25 / TRBV11-1
    ("CASSLSLAGGVNEQFF",  "LQIPWKLLK"),     # TCR4  TRAV8-2 / TRBV27
    ("CASSLMTENTEAFF",    "KILEGITLILK"),   # TCR9  TRAV8-3 / TRBV13
]

# ------------------------------------------------------------------ helpers
def cdr3_core(s: str) -> str:
    """Reduce a CDR3-beta to the IMGT junction core (residues strictly between
    the conserved C104 and F/W118) so that NetTCR's already-trimmed loops match
    pMTnet's full CDR3.

    Only strip anchors when BOTH are present (starts with C AND ends with F/W) —
    that pattern marks a *full* junction (pMTnet). A pre-trimmed NetTCR loop such
    as 'ASSLMTENTEAF' has no leading C, so its legitimate trailing F is kept and
    it still matches the full 'CASSLMTENTEAFF'. (Assumption: a trimmed core does
    not itself both start with C and end with F/W — true for essentially all real
    CDR3s; such a core would be over-stripped.)"""
    if not isinstance(s, str):
        return ""
    s = s.strip().upper()
    if len(s) >= 3 and s[0] == "C" and s[-1] in ("F", "W"):
        return s[1:-1]
    return s

def within_group_pct(series: pd.Series) -> pd.Series:
    """Percentile in [0,1] within the passed values; 1.0 = largest. Ties share
    the average rank. A group with 0 or 1 non-NaN values has no ordering, so it
    returns NaN for the whole group (NOT 0.5). A silent 0.5 masquerades as an
    'ambiguous / borderline' call when it actually means 'this tool did not score
    this CDR3' (a join miss) or 'only one peptide here' (no decoys) — see the
    join-miss warnings emitted by build_master()."""
    n = series.notna().sum()
    if n <= 1:
        return pd.Series(np.nan, index=series.index)
    r = series.rank(method="average")            # 1..n, larger value -> larger rank
    return (r - 1) / (n - 1)

def per_tcr_auc(pos_vals, neg_vals) -> float:
    """AUC = P(reactivity(pos) > reactivity(neg)); NaN if either side empty."""
    pos = np.asarray([v for v in pos_vals if not np.isnan(v)])
    neg = np.asarray([v for v in neg_vals if not np.isnan(v)])
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    try:
        u, _ = mannwhitneyu(pos, neg, alternative="greater")
        return u / (len(pos) * len(neg))
    except ValueError:
        return np.nan

# ------------------------------------------------------------------ loaders
def load_nettcr(path: str, sim_min: float = 0.95) -> pd.DataFrame:
    df = pd.read_csv(path)
    need = {"peptide", "A3", "B3", "prediction"}
    missing = need - set(df.columns)
    if missing:
        sys.exit(f"[nettcr] missing columns: {missing}. Got {list(df.columns)}")
    df = df.rename(columns={"prediction": "nettcr_score"})
    df["cdr3b_core"] = df["B3"].map(cdr3_core)
    df["cdr3a_core"] = df["A3"].map(cdr3_core)
    # tcr identity = paired core (NetTCR is paired); keep for reference
    df["tcr_id_seq"] = df["cdr3a_core"] + "|" + df["cdr3b_core"]
    df["peptide"] = df["peptide"].str.strip().str.upper()
    df["nettcr_score"] = pd.to_numeric(df["nettcr_score"], errors="coerce")

    # --- in-distribution / OOD flag ----------------------------------------
    # NetTCR-2.2 only emits a background `percentile_rank` for peptides it has a
    # calibrated background for (its training epitopes), and warns that any peptide
    # with training-similarity < 0.95 is volatile. Either signal, when present,
    # marks a row as reliably scorable; a peptide with neither is OOD and the tool
    # is effectively abstaining. Absent both columns, we cannot judge -> treat as
    # scorable (no gate) so behaviour is unchanged for minimal inputs.
    pr = pd.to_numeric(df["percentile_rank"], errors="coerce") if "percentile_rank" in df.columns else pd.Series(np.nan, index=df.index)
    sim_col = next((c for c in df.columns if c.lower() in
                    {"max_similarity_to_train", "similarity", "max_similarity"}), None)
    sim = pd.to_numeric(df[sim_col], errors="coerce") if sim_col else pd.Series(np.nan, index=df.index)
    df["nettcr_percentile_rank"] = pr
    if "percentile_rank" not in df.columns and sim_col is None:
        df["nettcr_scorable"] = True                         # no signal to gate on
    else:
        df["nettcr_scorable"] = pr.notna() | (sim >= sim_min)
    return df[["peptide", "cdr3b_core", "cdr3a_core", "tcr_id_seq",
               "nettcr_score", "nettcr_percentile_rank", "nettcr_scorable"]]

def load_pmtnet(path: str) -> pd.DataFrame:
    # sniff the delimiter — pMTnet's prediction.csv is comma-separated while the
    # *_w_rank.tsv export is tab-separated; auto-detect handles both.
    df = pd.read_csv(path, sep=None, engine="python")
    ren = {"CDR3": "cdr3b_full", "Antigen": "peptide", "HLA": "hla", "Rank": "pmtnet_rank"}
    # tolerate a headerless 4-column prediction.csv (CDR3,Antigen,HLA,Rank)
    if not ({"CDR3", "Antigen", "HLA"} <= set(df.columns)) and df.shape[1] == 4:
        df = pd.read_csv(path, sep=None, engine="python",
                         names=["CDR3", "Antigen", "HLA", "Rank"], header=None)
    for k in ren:
        if k not in df.columns:
            sys.exit(f"[pmtnet] missing column {k}. Got {list(df.columns)}")
    df = df.rename(columns=ren)
    df["cdr3b_core"] = df["cdr3b_full"].map(cdr3_core)
    df["peptide"] = df["peptide"].str.strip().str.upper()
    df["pmtnet_rank"] = pd.to_numeric(df["pmtnet_rank"], errors="coerce")
    # pMTnet: lower rank = more reactive -> reactivity signal is (-rank)
    df["pmtnet_signal"] = -df["pmtnet_rank"]
    return df[["peptide", "cdr3b_core", "hla", "pmtnet_rank", "pmtnet_signal"]]

def load_controls(path: str | None) -> pd.DataFrame:
    if path:
        c = pd.read_csv(path, sep=None, engine="python")
        c.columns = [x.lower() for x in c.columns]
        assert {"cdr3b", "peptide"} <= set(c.columns), "controls need cdr3b,peptide"
    else:
        c = pd.DataFrame(DEFAULT_CONTROLS, columns=["cdr3b", "peptide"])
    c["cdr3b_core"] = c["cdr3b"].map(cdr3_core)
    c["peptide"] = c["peptide"].str.strip().str.upper()
    c["is_cognate"] = True
    return c[["cdr3b_core", "peptide", "is_cognate"]].drop_duplicates()

# ------------------------------------------------------------------ core merge
def build_master(nettcr, pmtnet, controls, collapse_hla="best", expected_hla=None):
    """Outer-join the two tools on (cdr3b_core, peptide). pMTnet may carry
    several HLAs per pair; collapse_hla='best' keeps the most reactive
    (min rank); 'keep' keeps every HLA row (NetTCR value repeated).

    Returns (master, warnings). `expected_hla` (a set of allele strings) gates
    pMTnet rows: any row whose output HLA is not in the set is marked
    pmtnet_hla_valid=False (pMTnet silently substitutes alleles outside its
    pseudo-sequence dictionary, which invalidates the restricted prediction)."""
    if collapse_hla == "best":
        idx = pmtnet.groupby(["cdr3b_core", "peptide"])["pmtnet_rank"].idxmin()
        pmt = pmtnet.loc[idx].copy()
    else:
        pmt = pmtnet.copy()

    m = pd.merge(nettcr, pmt, on=["cdr3b_core", "peptide"], how="outer",
                 suffixes=("", ""))
    # label cognate / negative per (cdr3b, peptide)
    m = m.merge(controls, on=["cdr3b_core", "peptide"], how="left")
    m["is_cognate"] = m["is_cognate"].fillna(False)
    m["control"] = np.where(m["is_cognate"], "pc", "nc")

    # within-CDR3 reactivity percentiles (independently per tool)
    m["nettcr_pct"] = (m.groupby("cdr3b_core")["nettcr_score"]
                         .transform(within_group_pct))
    m["pmtnet_pct"] = (m.groupby("cdr3b_core")["pmtnet_signal"]
                         .transform(within_group_pct))

    # (d) combined, scaled score — equal-weight mean of the two harmonised
    #     percentiles (only where both exist); where one is missing, use the
    #     available one so the row is still ranked.
    both = m[["nettcr_pct", "pmtnet_pct"]]
    m["combined_pct"] = both.mean(axis=1, skipna=True)
    # rank-mean variant (robust to non-linear score spacing)
    m["combined_rankmean"] = (m.groupby("cdr3b_core")["combined_pct"]
                                .transform(within_group_pct))

    # ---- gate flags ------------------------------------------------------
    if "nettcr_scorable" not in m.columns:
        m["nettcr_scorable"] = m["nettcr_score"].notna()
    m["nettcr_scorable"] = m["nettcr_scorable"].fillna(False)
    if expected_hla:
        exp = {h.upper().replace("HLA-", "") for h in expected_hla}
        hnorm = m["hla"].astype(str).str.upper().str.replace("HLA-", "", regex=False)
        m["pmtnet_hla_valid"] = m["pmtnet_rank"].notna() & hnorm.isin(exp)
    else:
        m["pmtnet_hla_valid"] = m["pmtnet_rank"].notna()

    # ---- join-miss / OOD warnings ---------------------------------------
    warnings = []
    for cdr, g in m.groupby("cdr3b_core"):
        n_net = g["nettcr_score"].notna().sum()
        n_pmt = g["pmtnet_rank"].notna().sum()
        if n_net == 0:
            warnings.append(f"NetTCR did not score CDR3 {cdr} (join miss) — column blanked")
        elif n_net == 1:
            warnings.append(f"CDR3 {cdr}: only 1 NetTCR peptide — no within-CDR3 percentile (add decoys)")
        if n_pmt == 0:
            warnings.append(f"pMTnet did not score CDR3 {cdr} (join miss) — column blanked")
        elif n_pmt == 1:
            warnings.append(f"CDR3 {cdr}: only 1 pMTnet peptide — no within-CDR3 percentile (add decoys)")
        n_ood = int((~g["nettcr_scorable"] & g["nettcr_score"].notna()).sum())
        if n_ood:
            warnings.append(f"CDR3 {cdr}: {n_ood} NetTCR peptide(s) OOD (no percentile_rank / similarity<0.95) — sequence arm abstains")
        n_badhla = int((g["pmtnet_rank"].notna() & ~g["pmtnet_hla_valid"]).sum())
        if expected_hla and n_badhla:
            warnings.append(f"CDR3 {cdr}: {n_badhla} pMTnet row(s) with unexpected HLA — excluded from concordance")
    return m, warnings

# ------------------------------------------------------------------ (a) intra
def intra_tool(master):
    rows = []
    for cdr, g in master.groupby("cdr3b_core"):
        for tool, col in [("NetTCR2.2", "nettcr_pct"), ("pMTnet", "pmtnet_pct")]:
            g2 = g.dropna(subset=[col])
            if g2.empty:
                continue
            pos = g2.loc[g2.control == "pc", col].tolist()
            neg = g2.loc[g2.control == "nc", col].tolist()
            n = len(g2)
            for _, r in g2[g2.control == "pc"].iterrows():
                # rank of cognate (1 = most reactive)
                rank1 = int((g2[col] > r[col]).sum() + 1)
                rows.append(dict(cdr3b_core=cdr, tool=tool, peptide=r["peptide"],
                                 n_peptides=n, cognate_pct=round(r[col], 4),
                                 cognate_rank=rank1,
                                 per_tcr_auc=round(per_tcr_auc(pos, neg), 4)
                                             if neg else np.nan,
                                 n_neg=len(neg)))
    return pd.DataFrame(rows)

def pc_beats_nc_global(master):
    """Count, per tool, (pc,nc) pairs sharing a CDR3 where pc out-ranks nc."""
    out = {}
    for tool, col in [("NetTCR2.2", "nettcr_pct"), ("pMTnet", "pmtnet_pct")]:
        wins = tot = 0
        for _, g in master.groupby("cdr3b_core"):
            g2 = g.dropna(subset=[col])
            pos = g2.loc[g2.control == "pc", col].values
            neg = g2.loc[g2.control == "nc", col].values
            for p in pos:
                for q in neg:
                    tot += 1
                    if p > q:
                        wins += 1
        out[tool] = (wins, tot, (wins / tot) if tot else np.nan)
    return out

# ------------------------------------------------------------------ (b) inter
def inter_tool(master, thr):
    both = master.dropna(subset=["nettcr_pct", "pmtnet_pct"]).copy()
    both["nettcr_call"] = both["nettcr_pct"] >= thr
    both["pmtnet_call"] = both["pmtnet_pct"] >= thr
    # global Spearman on harmonised percentiles
    rho, p = spearmanr(both["nettcr_pct"], both["pmtnet_pct"]) if len(both) > 2 else (np.nan, np.nan)
    # 2x2 agreement of reactive/non-reactive calls
    ct = pd.crosstab(both["nettcr_call"], both["pmtnet_call"])
    # per-CDR3 Spearman + cognate agreement
    rows = []
    for cdr, g in both.groupby("cdr3b_core"):
        if len(g) > 2:
            r_, _ = spearmanr(g["nettcr_pct"], g["pmtnet_pct"])
        else:
            r_ = np.nan
        cog = g[g.control == "pc"]
        rows.append(dict(cdr3b_core=cdr, n=len(g), spearman=round(r_, 3),
                         cognate_reactive_both=int(((cog.nettcr_call) & (cog.pmtnet_call)).sum()),
                         cognate_nettcr_only=int(((cog.nettcr_call) & (~cog.pmtnet_call)).sum()),
                         cognate_pmtnet_only=int(((~cog.nettcr_call) & (cog.pmtnet_call)).sum()),
                         cognate_neither=int(((~cog.nettcr_call) & (~cog.pmtnet_call)).sum())))
    return both, rho, p, ct, pd.DataFrame(rows)

# ---------------------------------------------- (c) gated concordance + kappa
def cohen_kappa(a, b) -> float:
    """Cohen's kappa for two binary label vectors. NaN if <2 pairs or a class
    is degenerate (both raters all-one-class -> agreement undefined)."""
    a = np.asarray(a, int); b = np.asarray(b, int)
    n = len(a)
    if n < 2:
        return np.nan
    po = float(np.mean(a == b))
    pe = sum(np.mean(a == c) * np.mean(b == c) for c in (0, 1))
    if pe >= 1.0:
        return np.nan
    return (po - pe) / (1 - pe)


def gated_concordance(master, nettcr_binder_pct, pmtnet_binder_rank):
    """Concordance on the subset BOTH tools can legitimately score:
    NetTCR in-distribution (nettcr_scorable) AND pMTnet HLA-valid.
    Ranking agreement = Spearman on within-CDR3 percentiles.
    Call agreement    = Cohen's kappa on calibrated binder calls:
        NetTCR binder  <=> percentile_rank <= nettcr_binder_pct   (percent)
        pMTnet binder  <=> pmtnet_rank      <= pmtnet_binder_rank  (fraction)
    """
    elig = master[
        master["nettcr_scorable"].fillna(False)
        & master["pmtnet_hla_valid"].fillna(False)
        & master["nettcr_score"].notna()
        & master["pmtnet_rank"].notna()
    ].copy()
    out = dict(n_eligible=len(elig))
    if len(elig) >= 2:
        elig["nettcr_binder"] = (elig["nettcr_percentile_rank"] <= nettcr_binder_pct).astype(int)
        elig["pmtnet_binder"] = (elig["pmtnet_rank"] <= pmtnet_binder_rank).astype(int)
        out["kappa"] = cohen_kappa(elig["nettcr_binder"], elig["pmtnet_binder"])
        out["crosstab"] = pd.crosstab(elig["nettcr_binder"].map({1: "binder", 0: "non"}),
                                      elig["pmtnet_binder"].map({1: "binder", 0: "non"}))
        if elig[["nettcr_pct", "pmtnet_pct"]].dropna().shape[0] >= 3:
            rho, p = spearmanr(elig["nettcr_pct"], elig["pmtnet_pct"], nan_policy="omit")
        else:
            rho, p = np.nan, np.nan
        out["spearman"], out["spearman_p"] = rho, p
        out["n_both_binder"] = int(((elig.nettcr_binder == 1) & (elig.pmtnet_binder == 1)).sum())
    else:
        out.update(kappa=np.nan, crosstab=None, spearman=np.nan, spearman_p=np.nan, n_both_binder=0)
    return out, elig


def _band(x, cuts, names):
    if x != x:  # NaN
        return "undefined"
    for c, nm in zip(cuts, names):
        if x < c:
            return nm
    return names[-1]


def interpret_verdict(master, intra, gated, min_pairs=5):
    """Return a short list of plain-English lines: a one-line verdict + support."""
    lines = []
    n = gated["n_eligible"]
    rho, kap = gated.get("spearman", np.nan), gated.get("kappa", np.nan)

    # cognate recovery, split by whether the tool could actually score it
    def cognate_reco(tool):
        sub = intra[intra.tool == tool]
        top = int((sub.cognate_pct >= 0.8).sum())
        return top, len(sub)
    net_top, net_tot = cognate_reco("NetTCR2.2")
    pmt_top, pmt_tot = cognate_reco("pMTnet")

    # OOD / invalid cognate CDR3s -> route to structure
    cog = master[master.is_cognate]
    ood = sorted(set(cog.loc[~cog.nettcr_scorable.fillna(False), "cdr3b_core"])
                 | set(cog.loc[~cog.pmtnet_hla_valid.fillna(False), "cdr3b_core"]))

    if n < min_pairs:
        lines.append(
            f"VERDICT: inconclusive — only {n} jointly-scorable pair(s) "
            f"(NetTCR in-distribution AND pMTnet HLA-valid). Not enough to certify concordance.")
        lines.append(
            "  Both sequence tools abstain on the out-of-distribution / wrong-HLA targets, "
            "so their disagreement there is co-failure, not a measurable disagreement.")
    else:
        rband = _band(abs(rho), [0.2, 0.4, 0.6, 0.8], ["negligible", "weak", "moderate", "strong", "very strong"])
        kband = _band(kap, [0.0, 0.2, 0.4, 0.6, 0.8], ["poor", "slight", "fair", "moderate", "substantial", "almost perfect"])
        sign = "agreement" if (rho == rho and rho >= 0) else "INVERSE ordering"
        lines.append(
            f"VERDICT on {n} jointly-scorable pairs: ranking {rband} ({sign}, Spearman={rho:.2f}); "
            f"binder-call agreement {kband} (Cohen's kappa={kap:.2f}).")

    lines.append(
        f"  Cognate recovery (ranked in top 20% of its group): "
        f"NetTCR {net_top}/{net_tot}, pMTnet {pmt_top}/{pmt_tot}.")
    if ood:
        lines.append(
            f"  Sequence arm cannot adjudicate CDR3(s) {', '.join(ood)} "
            f"(OOD peptide and/or HLA pMTnet can't restrict) -> route to the structure arm.")
    lines.append(
        "  Report concordance ONLY on the jointly-scorable subset; elsewhere the honest "
        "statement is 'sequence arm abstains', which is the motivation for TCRmodel2 + STAG-LLM.")
    return lines


# ------------------------------------------------------------------ plots
def plot_heatmap(master, outpath):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cdrs = [c for c in master["cdr3b_core"].dropna().unique()]
    ncol = len(cdrs)
    fig, axes = plt.subplots(1, ncol, figsize=(max(4, 3.9 * ncol), 6),
                             squeeze=False, gridspec_kw={"wspace": 0.75})
    for ax, cdr in zip(axes[0], cdrs):
        g = master[master.cdr3b_core == cdr].copy()
        g = g.sort_values("combined_pct", ascending=False)
        mat = g[["nettcr_pct", "pmtnet_pct"]].values.astype(float)
        im = ax.imshow(mat, aspect="auto", cmap="RdYlBu_r", vmin=0, vmax=1)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["NetTCR", "pMTnet"], fontsize=8)
        ax.set_yticks(range(len(g)))
        labels = [(("\u2605 " if c == "pc" else "") + p)
                  for p, c in zip(g["peptide"], g["control"])]
        ax.set_yticklabels(labels, fontsize=7)
        ax.set_title(cdr, fontsize=8)
        for (yy, xx), v in np.ndenumerate(mat):
            if not np.isnan(v):
                ax.text(xx, yy, f"{v:.2f}", ha="center", va="center",
                        fontsize=6, color="black")
    fig.suptitle("Within-CDR3 reactivity percentile (1.0 = most reactive)  \u00b7  \u2605 = cognate control",
                 fontsize=10)
    fig.colorbar(im, ax=axes[0].tolist(), fraction=0.025, pad=0.02)
    fig.savefig(outpath, dpi=150, bbox_inches="tight"); plt.close(fig)

def plot_venn(reactive_net, reactive_pmt, outpath):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    only_n = reactive_net - reactive_pmt
    only_p = reactive_pmt - reactive_net
    both = reactive_net & reactive_pmt
    fig, ax = plt.subplots(figsize=(6, 4)); ax.set_axis_off()
    ax.set_xlim(0, 10); ax.set_ylim(0, 6)
    ax.add_patch(Circle((4, 3), 2.1, alpha=.45, color="#c1543a"))
    ax.add_patch(Circle((6, 3), 2.1, alpha=.45, color="#2e7d52"))
    ax.text(2.6, 3, str(len(only_n)), ha="center", va="center", fontsize=15)
    ax.text(7.4, 3, str(len(only_p)), ha="center", va="center", fontsize=15)
    ax.text(5.0, 3, str(len(both)),  ha="center", va="center", fontsize=15, fontweight="bold")
    ax.text(3.1, 5.4, "NetTCR-2.2", ha="center", fontsize=10, color="#c1543a")
    ax.text(6.9, 5.4, "pMTnet",     ha="center", fontsize=10, color="#2e7d52")
    ax.set_title("Reactive-called (cdr3, peptide) pairs", fontsize=11)
    fig.savefig(outpath, dpi=150, bbox_inches="tight"); plt.close(fig)

def plot_dotplot(master, outpath):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cdrs = [c for c in master["cdr3b_core"].dropna().unique()]
    fig, axes = plt.subplots(1, len(cdrs), figsize=(max(4, 3.2 * len(cdrs)), 4),
                             squeeze=False, sharey=True)
    for ax, cdr in zip(axes[0], cdrs):
        g = master[master.cdr3b_core == cdr]
        for tool, col, dx, col_c in [("NetTCR", "nettcr_pct", -0.12, "#c1543a"),
                                     ("pMTnet", "pmtnet_pct", 0.12, "#2e7d52")]:
            neg = g[g.control == "nc"][col].dropna()
            pos = g[g.control == "pc"][col].dropna()
            ax.scatter(np.full(len(neg), (0 if tool == "NetTCR" else 1)) + dx + np.random.uniform(-.05, .05, len(neg)),
                       neg, s=18, color=col_c, alpha=.4, label=f"{tool} nc")
            ax.scatter(np.full(len(pos), (0 if tool == "NetTCR" else 1)) + dx,
                       pos, s=90, marker="*", color=col_c, edgecolor="black",
                       linewidth=.6, zorder=3)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["NetTCR", "pMTnet"], fontsize=8)
        ax.set_title(cdr, fontsize=8); ax.set_ylim(-0.05, 1.05)
        ax.axhline(0.5, ls="--", lw=.7, color="grey")
    axes[0][0].set_ylabel("within-CDR3 reactivity pct")
    fig.suptitle("Cognate (\u2605) vs negatives (\u25cf) \u2014 cognate should sit near 1.0", fontsize=10)
    fig.savefig(outpath, dpi=150, bbox_inches="tight"); plt.close(fig)

# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nettcr", required=True)
    ap.add_argument("--pmtnet", required=True)
    ap.add_argument("--controls", default=None,
                    help="TSV/CSV with columns cdr3b,peptide (defaults to the 3 JPST cognate pairs)")
    ap.add_argument("--outdir", default="module4_concordance_out")
    ap.add_argument("--reactive-threshold", type=float, default=0.5,
                    help="within-CDR3 percentile at/above which a peptide is 'reactive-called'")
    ap.add_argument("--collapse-hla", choices=["best", "keep"], default="best")
    ap.add_argument("--expected-hla", nargs="+", default=None,
                    help="alleles pMTnet was meant to restrict to (e.g. A*02:01 A*11:01 A*33:03); "
                         "pMTnet rows with any other HLA are excluded from concordance")
    ap.add_argument("--nettcr-sim-min", type=float, default=0.95,
                    help="min NetTCR training-similarity to treat a peptide as in-distribution "
                         "(only used if a similarity column is present)")
    ap.add_argument("--nettcr-binder-pct", type=float, default=5.0,
                    help="NetTCR percentile_rank (percent) at/below which a pair is a binder call "
                         "(convention-dependent; NetTCR-2.2 has no fixed cutoff — tune to your data)")
    ap.add_argument("--pmtnet-binder-rank", type=float, default=0.02,
                    help="pMTnet rank (fraction) at/below which a pair is a binder call")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    nettcr = load_nettcr(args.nettcr, sim_min=args.nettcr_sim_min)
    pmtnet = load_pmtnet(args.pmtnet)
    controls = load_controls(args.controls)

    master, warnings = build_master(nettcr, pmtnet, controls,
                                    collapse_hla=args.collapse_hla,
                                    expected_hla=args.expected_hla)
    master.to_csv(os.path.join(args.outdir, "merged_harmonized.tsv"),
                  sep="\t", index=False)

    # (a) intra-tool
    intra = intra_tool(master)
    intra.to_csv(os.path.join(args.outdir, "intra_tool_summary.tsv"), sep="\t", index=False)
    glob = pc_beats_nc_global(master)

    # (b) inter-tool
    both, rho, pval, ct, inter = inter_tool(master, args.reactive_threshold)
    inter.to_csv(os.path.join(args.outdir, "inter_tool_summary.tsv"), sep="\t", index=False)

    # (c) gated concordance (clean subset) + Cohen's kappa + verdict
    gated, elig = gated_concordance(master, args.nettcr_binder_pct, args.pmtnet_binder_rank)
    elig.to_csv(os.path.join(args.outdir, "concordance_eligible_subset.tsv"), sep="\t", index=False)
    verdict = interpret_verdict(master, intra, gated)

    # (c) plots
    thr = args.reactive_threshold
    reactive_net = set(map(tuple, both.loc[both.nettcr_pct >= thr, ["cdr3b_core", "peptide"]].values))
    reactive_pmt = set(map(tuple, both.loc[both.pmtnet_pct >= thr, ["cdr3b_core", "peptide"]].values))
    plot_heatmap(master, os.path.join(args.outdir, "concordance_heatmap.png"))
    plot_venn(reactive_net, reactive_pmt, os.path.join(args.outdir, "reactive_venn.png"))
    plot_dotplot(master, os.path.join(args.outdir, "per_tcr_rank_dotplot.png"))

    # ---- console report ----
    line = "=" * 70
    print(line)
    print("MODULE 4 — NetTCR-2.2 vs pMTnet concordance")
    print(line)
    print(f"master rows: {len(master)} | CDR3s: {master.cdr3b_core.nunique()} | "
          f"cognate pairs found: {int(master.is_cognate.sum())}")
    print(f"pairs scored by BOTH tools: {len(both)}")
    print("\n(a) INTRA-TOOL — does the cognate out-rank its negatives?")
    if not intra.empty:
        for _, r in intra.iterrows():
            print(f"    {r.tool:9s} {r.cdr3b_core:16s} {r.peptide:12s} "
                  f"rank {r.cognate_rank}/{r.n_peptides}  pct={r.cognate_pct}  AUC={r.per_tcr_auc}")
    print("    global pc-beats-nc win-rate:")
    for tool, (w, t, wr) in glob.items():
        print(f"        {tool:9s} {w}/{t}  = {wr:.3f}" if t else f"        {tool}: no pairs")
    print(f"\n(b) INTER-TOOL (all both-scored pairs, incl. OOD) — "
          f"Spearman(NetTCR_pct, pMTnet_pct) = {rho:.3f} (p={pval:.2g})")
    print("    reactive-call agreement (rows=NetTCR, cols=pMTnet):")
    print("    " + ct.to_string().replace("\n", "\n    "))

    # ---- data-quality warnings ----
    if warnings:
        print("\n[!] data-quality flags:")
        for w in warnings:
            print(f"    - {w}")

    # ---- (c) gated concordance ----
    print(f"\n(c) GATED CONCORDANCE — only pairs both tools can legitimately score")
    print(f"    (NetTCR in-distribution AND pMTnet HLA-valid): n = {gated['n_eligible']}")
    if gated["crosstab"] is not None:
        sp = gated["spearman"]
        print(f"    ranking agreement  Spearman = {sp:.3f}" if sp == sp else
              "    ranking agreement  Spearman = n/a")
        print(f"    call agreement     Cohen's kappa = {gated['kappa']:.3f}   "
              f"(NetTCR pr<= {args.nettcr_binder_pct}%, pMTnet rank<= {args.pmtnet_binder_rank})")
        print("    binder-call cross-tab (rows=NetTCR, cols=pMTnet):")
        print("    " + gated["crosstab"].to_string().replace("\n", "\n    "))
    else:
        print("    (too few jointly-scorable pairs to compute kappa/Spearman)")

    # ---- conclusion ----
    print("\n" + "-" * 70)
    for ln in verdict:
        print(ln)
    print("-" * 70)

    print(f"\nOutputs written to: {args.outdir}/")
    print(line)


if __name__ == "__main__":
    main()
