#!/usr/bin/env python3
"""
Joint LLR calibration: MHCflurry + PRIME, gated by MS/MS and self-similarity
=============================================================================

Fits ONE logistic model on both predictors against an IEDB-labelled background,
because PRIME already contains presentation information (it is built on
MixMHCpred and reports %RankBinding alongside %Rank). Adding separately-fitted
MHCflurry and PRIME LLRs would double-count binding; a joint fit absorbs the
shared variance into the coefficients.

    logit P(immunogenic) = a + b1*log10(MHCflurry_pct) + b2*log10(PRIME_rank)
    LLR = logit - log(prior / (1 - prior))

LLR > 0 favours immunogenic. Abstention is LLR = 0 by construction.

Scoring pipeline for candidates
-------------------------------
    1. GATE   (hard pass/fail, never weighted)
         - MS/MS q <= --q-max
         - no exact self-proteome match
         - no exact / anchor-only HLA Ligand Atlas match
         - self distance >= --self-min          (optional)
    2. SCORE  joint LLR from the fitted model
    3. ABSTAIN LLR = 0 where the restricting allele != the calibrated allele

CRITICAL - use the same MHCflurry output type everywhere
--------------------------------------------------------
MHCflurry's affinity predictor emits `prediction` (nM) / `prediction_percentile`;
the presentation predictor emits `presentation_score` / `presentation_percentile`.
These are different models on different scales. Background and candidates MUST
be scored with the same one. --mhc-col selects it; the script refuses to run if
the chosen column is missing from either table.

Usage
  python joint_llr_calibration.py \\
      --bg-mhc mhcflurry_bg.tsv --bg-prime prime_bg.txt --iedb tcell_export.tsv \\
      --panel-mhc panel_mhcflurry.tsv --panel-prime panel_prime.txt \\
      --mhc-col prediction_percentile --prime-col "%Rank_A1101" \\
      --allele "HLA-A*11:01" --gates panel_gates.tsv --out joint_llr.tsv --plot joint.png
"""
from __future__ import annotations
import argparse, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

AA = "ACDEFGHIKLMNPQRSTVWY"
POS_C, NEG_C, PAN_P, PAN_N = "#009E73", "#E69F00", "#0072B2", "#555555"


def parse_iedb(path, conflict="positive"):
    t = pd.read_csv(path, sep="\t")
    t.columns = [c.strip().strip('"') for c in t.columns]
    ep = next(c for c in t.columns if "Epitope" in c)
    ad = next(c for c in t.columns if "Assay Description" in c)
    t["peptide"] = t[ep].astype(str).str.strip().str.strip('"').str.split().str[0].str.upper()
    t["outcome"] = t[ad].astype(str).str.extract(r"(Positive|Negative)", flags=re.I)[0].str.capitalize()
    t = t[t.peptide.str.fullmatch(f"[{AA}]{{8,14}}") & t.outcome.notna()]
    g = t.groupby("peptide")["outcome"].agg(n="size", npos=lambda s: (s == "Positive").sum())
    if conflict == "positive":
        g["y"] = (g.npos > 0).astype(int)
    elif conflict == "negative":
        g["y"] = (g.npos == g.n).astype(int)
    else:
        g = g[(g.npos == 0) | (g.npos == g.n)]; g["y"] = (g.npos > 0).astype(int)
    return g.reset_index()[["peptide", "y"]]


def load_scores(path, pep_col_cands, val_col, allele=None, allele_col_cands=("allele", "BestAllele")):
    d = pd.read_csv(path, sep=None, engine="python", comment="#")
    d.columns = [c.strip() for c in d.columns]
    pc = next((c for c in d.columns if c.lower() in pep_col_cands), None)
    if pc is None:
        sys.exit(f"{path}: no peptide column (tried {pep_col_cands}); have {list(d.columns)}")
    if val_col not in d.columns:
        sys.exit(f"{path}: column {val_col!r} not present; have {list(d.columns)}")
    d = d.rename(columns={pc: "peptide"})
    d["peptide"] = d["peptide"].astype(str).str.strip().str.upper()
    ac = next((c for c in d.columns if c in allele_col_cands), None)
    if allele and ac:
        norm = lambda s: str(s).upper().replace("HLA-", "").replace("*", "").replace(":", "")
        d = d[d[ac].map(norm) == norm(allele)]
    d = d[["peptide", val_col]].dropna()
    before = len(d)
    d = d.drop_duplicates("peptide")
    if before != len(d):
        print(f"  [{path}] dropped {before-len(d)} duplicate peptide rows")
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bg-mhc", required=True, nargs="+",
                    help="IEDB background MHCflurry table(s); positives and negatives may be separate files")
    ap.add_argument("--bg-prime", required=True)
    ap.add_argument("--iedb", required=True)
    ap.add_argument("--panel-mhc", required=True)
    ap.add_argument("--panel-prime", required=True)
    ap.add_argument("--mhc-col", default="prediction_percentile")
    ap.add_argument("--prime-col", default="%Rank_A1101")
    ap.add_argument("--prime-binding-col", default="%RankBinding_A1101")
    ap.add_argument("--binding-max", type=float, default=2.0)
    ap.add_argument("--allele", default="HLA-A*11:01")
    ap.add_argument("--conflict", choices=["positive", "negative", "drop"], default="positive")
    ap.add_argument("--gates", default=None,
                    help="TSV of candidate gates: peptide, q_value, exact_self, exact_atlas, "
                         "anchor_only_atlas, self_distance, restricting_allele")
    ap.add_argument("--q-max", type=float, default=0.01)
    ap.add_argument("--self-min", type=float, default=None)
    ap.add_argument("--floor", type=float, default=1e-3)
    ap.add_argument("--out", default="joint_llr.tsv")
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()

    # ---- background ----
    bg_m = pd.concat([load_scores(p, {"peptide"}, args.mhc_col, args.allele)
                      for p in args.bg_mhc]).drop_duplicates("peptide")
    bg_p = load_scores(args.bg_prime, {"peptide"}, args.prime_col)
    bgb = pd.read_csv(args.bg_prime, sep="\t", comment="#").drop_duplicates("Peptide")
    if args.prime_binding_col in bgb.columns:
        bgb = bgb.rename(columns={"Peptide": "peptide"})[["peptide", args.prime_binding_col]]
        bg_p = bg_p.merge(bgb, on="peptide", how="left")
    lab = parse_iedb(args.iedb, args.conflict)

    bg = bg_m.merge(bg_p, on="peptide").merge(lab, on="peptide")
    # candidate list comes from the PANEL MHCflurry table: --panel-prime may be a
    # combined file containing both the panel and the background
    panel_pep = set(pd.read_csv(args.panel_mhc, sep=None, engine="python")
                    .iloc[:, 0].astype(str).str.strip().str.upper())
    n0 = len(bg); bg = bg[~bg.peptide.isin(panel_pep)]
    if n0 != len(bg):
        print(f"[bg] removed {n0-len(bg)} peptides that also appear in the candidate panel")
    if args.binding_max > 0 and args.prime_binding_col in bg.columns:
        n1 = len(bg); bg = bg[bg[args.prime_binding_col] <= args.binding_max]
        print(f"[bg] binder-matched {args.prime_binding_col} <= {args.binding_max}: {n1} -> {len(bg)}")

    bg["x_mhc"] = np.log10(bg[args.mhc_col].clip(args.floor))
    bg["x_prime"] = np.log10(bg[args.prime_col].clip(args.floor))
    bg = bg.dropna(subset=["x_mhc", "x_prime", "y"])
    npos, nneg = int(bg.y.sum()), int((1 - bg.y).sum())
    print(f"[bg] n={len(bg)}  positives={npos}  negatives={nneg}")
    if npos < 10 or nneg < 10:
        sys.exit("background too small to fit")

    rho, prho = spearmanr(bg.x_mhc, bg.x_prime)
    print(f"[collinearity] Spearman(log MHCflurry, log PRIME) = {rho:.3f} (p={prho:.2g})")
    if abs(rho) > 0.6:
        print("   -> strongly correlated; the JOINT fit is essential (separate LLRs would double-count)")

    for nm, col in (("MHCflurry", "x_mhc"), ("PRIME", "x_prime")):
        auc = roc_auc_score(bg.y, -bg[col])
        p = mannwhitneyu(bg.loc[bg.y == 1, col], bg.loc[bg.y == 0, col], alternative="less").pvalue
        print(f"[univariate] {nm}: AUC={auc:.3f}  p={p:.2g}")

    X = bg[["x_mhc", "x_prime"]].values
    m = LogisticRegression().fit(X, bg.y.values)
    a, (b1, b2) = float(m.intercept_[0]), m.coef_[0]
    prior = float(bg.y.mean()); lp = np.log(prior / (1 - prior))
    auc_j = roc_auc_score(bg.y, m.decision_function(X))
    print(f"[joint] logit P = {a:.3f} + {b1:.3f}*logMHC + {b2:.3f}*logPRIME")
    print(f"[joint] AUC={auc_j:.3f}   prior={prior:.3f}")

    # ---- candidates ----
    pm = load_scores(args.panel_mhc, {"peptide"}, args.mhc_col)
    pp = load_scores(args.panel_prime, {"peptide"}, args.prime_col)
    pp = pp[pp.peptide.isin(panel_pep)]          # --panel-prime may be a combined file
    pan = pm.merge(pp, on="peptide", how="outer")
    pan = pan[pan.peptide.isin(panel_pep)]
    pan["x_mhc"] = np.log10(pan[args.mhc_col].clip(args.floor))
    pan["x_prime"] = np.log10(pan[args.prime_col].clip(args.floor))
    ok = pan[["x_mhc", "x_prime"]].notna().all(axis=1)
    pan["LLR_joint"] = np.nan
    pan.loc[ok, "LLR_joint"] = (a + b1 * pan.loc[ok, "x_mhc"] + b2 * pan.loc[ok, "x_prime"]) - lp
    pan["odds_multiplier"] = np.exp(pan["LLR_joint"])
    pan["post_prob_at_prior"] = 1 / (1 + np.exp(-(lp + pan["LLR_joint"])))

    # ---- gates ----
    pan["gate_pass"] = True; pan["gate_reason"] = ""
    if args.gates:
        g = pd.read_csv(args.gates, sep=None, engine="python")
        g.columns = [c.strip().lower() for c in g.columns]
        g["peptide"] = g["peptide"].astype(str).str.upper()
        pan = pan.merge(g, on="peptide", how="left")
        def fail(row):
            r = []
            if "q_value" in pan.columns and pd.notna(row.get("q_value")) and row["q_value"] > args.q_max:
                r.append(f"q>{args.q_max}")
            for c, msg in (("exact_self", "exact self match"),
                           ("exact_atlas", "exact atlas match"),
                           ("anchor_only_atlas", "anchor-only atlas match")):
                if c in pan.columns and bool(row.get(c, False)):
                    r.append(msg)
            if args.self_min and "self_distance" in pan.columns and \
               pd.notna(row.get("self_distance")) and row["self_distance"] < args.self_min:
                r.append(f"self_distance<{args.self_min}")
            return "; ".join(r)
        pan["gate_reason"] = pan.apply(fail, axis=1)
        pan["gate_pass"] = pan["gate_reason"] == ""
        if "restricting_allele" in pan.columns:
            norm = lambda s: str(s).upper().replace("HLA-", "").replace("*", "").replace(":", "")
            off = pan["restricting_allele"].notna() & \
                  (pan["restricting_allele"].map(norm) != norm(args.allele))
            pan.loc[off, "LLR_joint"] = 0.0
            pan.loc[off, "gate_reason"] = (pan.loc[off, "gate_reason"] + "; ").str.lstrip("; ") + \
                                          f"ABSTAIN (not {args.allele})"
            print(f"[abstain] {int(off.sum())} candidates restricted by another allele -> LLR = 0")

    pan = pan.sort_values("LLR_joint", ascending=False)
    pan.to_csv(args.out, sep="\t", index=False)
    print(f"\nwrote {args.out}")
    cols = [c for c in ["peptide", args.mhc_col, args.prime_col, "LLR_joint",
                        "odds_multiplier", "post_prob_at_prior", "gate_pass", "gate_reason"]
            if c in pan.columns]
    print(pan[cols].round(3).to_string(index=False))

    if args.plot:
        fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.32 * len(pan) + 2.0)))
        d = pan.dropna(subset=["LLR_joint"]).sort_values("LLR_joint")
        cols_ = [PAN_N if not p else PAN_P for p in d.get("gate_pass", pd.Series(True, index=d.index))]
        ax.barh(range(len(d)), d["LLR_joint"], color=cols_, edgecolor="black", lw=0.5)
        ax.set_yticks(range(len(d))); ax.set_yticklabels(d["peptide"], fontsize=8,
                                                          family="monospace")
        ax.axvline(0, color="#B22222", ls="--", lw=1.5)
        ax.set_xlabel("joint log-likelihood ratio (MHCflurry + PRIME)", fontsize=10)
        ax.set_title(f"Joint calibrated LLR  \u00b7  background AUC = {auc_j:.3f}, "
                     f"n = {len(bg)}", fontsize=11, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(handles=[Line2D([], [], marker="s", ls="none", color=PAN_P, ms=9,
                                  label="passes gates"),
                           Line2D([], [], marker="s", ls="none", color=PAN_N, ms=9,
                                  label="gated out / abstain")],
                  frameon=False, fontsize=8.5, loc="lower right")
        fig.tight_layout(); fig.savefig(args.plot, dpi=150, bbox_inches="tight")
        print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()
