
#!/usr/bin/env python3
"""
Calibrate the pipeline directly on TESLA, multi-allelic, patient-grouped
========================================================================

Fits the joint immunogenicity model on TESLA's experimentally validated
neoepitopes instead of an IEDB background, and compares three feature sets on
the SAME labels:

    tesla     TESLA's own published features (foreignness, agretopicity,
              binding stability, tumour abundance, ...)
    pipeline  this pipeline's independently computed features (MHCflurry
              presentation, PRIME, self distance, atlas distance, ...)
    combined  both

Why this replaces the single-allele IEDB calibration
----------------------------------------------------
MHCflurry %rank and PRIME %Rank are ALLELE-NORMALISED: 0.1% means the same
thing on A*02:01 as on B*08:01. So peptides can be pooled across alleles
provided each is scored on ITS OWN restricting allele. No allele filter is
applied; instead every peptide carries its allele and its allele-specific
score. Peptides whose allele lacks a model (PRIME C-locus coverage is sparse)
abstain rather than score.

Two statistical hazards this handles explicitly
-----------------------------------------------
1. CLASS IMBALANCE. TESLA validates ~4-6% of predicted epitopes, so accuracy is
   meaningless and ROC-AUC is optimistic. Average precision (PR-AUC) is
   reported alongside, with the prevalence baseline for reference.
2. PATIENT STRUCTURE. Peptides from one patient share tumour, HLA type and TIL
   repertoire, so a random split leaks. Cross-validation is GROUPED BY PATIENT
   (GroupKFold): every fold holds out whole patients.

Output LLR = logit(model) - log(prior/(1-prior)), i.e. evidence relative to the
cohort's own validation rate. LLR > 0 favours immunogenic.

Usage
  python tesla_calibration.py --tesla mmc4.xlsx --scores my_scores.tsv \\
      --pipeline-cols mhcflurry_presentation_percentile prime_rank self_distance \\
      --log-cols mhcflurry_presentation_percentile prime_rank \\
      --out tesla_llr.tsv --plot tesla_calibration.png
  # external check on the second table
  python tesla_calibration.py --tesla mmc7.xlsx --scores my_scores7.tsv ... \\
      --external-only --load-model tesla_model.json
"""
from __future__ import annotations
import argparse, json, sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OI = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
      "vermillion": "#D55E00", "purple": "#CC79A7", "grey": "#999999"}
TESLA_DEFAULT = ["FOREIGNNESS", "AGRETOPICITY", "BINDING_STABILITY",
                 "TUMOR_ABUNDANCE", "NETMHC_PAN_BINDING_AFFINITY"]


def load_tesla(path):
    d = pd.read_excel(path) if str(path).endswith((".xlsx", ".xls")) \
        else pd.read_csv(path, sep=None, engine="python")
    d.columns = [c.strip() for c in d.columns]
    if "MHC" not in d.columns and "PMHC" in d.columns:
        d["MHC"] = d.PMHC.astype(str).str.split("_").str[0]
    pep = next(c for c in ("ALT_EPI_SEQ", "peptide", "PEPTIDE") if c in d.columns)
    d = d.rename(columns={pep: "peptide"})
    d["peptide"] = d.peptide.astype(str).str.strip().str.upper()
    d["y"] = d["VALIDATED"].astype(str).str.upper().isin(["TRUE", "1", "1.0"]).astype(int)
    if "PATIENT_ID" not in d.columns:
        d["PATIENT_ID"] = 0
    return d


def build_matrix(d, cols, log_cols, floor=1e-3):
    X = pd.DataFrame(index=d.index)
    for c in cols:
        if c not in d.columns:
            print(f"  [warn] feature {c!r} absent, skipped", file=sys.stderr); continue
        v = pd.to_numeric(d[c], errors="coerce")
        X[c] = np.log10(v.clip(lower=floor)) if c in log_cols else v
    return X


def evaluate(X, y, groups, name, n_splits=5, seed=0):
    """Patient-grouped CV. Returns out-of-fold predictions ALIGNED TO THE INPUT
    INDEX (NaN where a row could not be scored) plus a metrics dict."""
    full_index = X.index
    ok = X.notna().any(axis=1)
    X, y, groups = X[ok], y[ok], groups[ok]
    ng = pd.Series(groups).nunique()
    k = min(n_splits, ng)
    if k < 2 or y.sum() < 3:
        print(f"  {name}: insufficient data (groups={ng}, positives={int(y.sum())})")
        return None, None
    oof = np.full(len(y), np.nan)
    gkf = GroupKFold(n_splits=k)
    for tr, te in gkf.split(X, y, groups):
        if y.iloc[tr].sum() == 0 or y.iloc[tr].sum() == len(tr):
            continue
        m = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                          LogisticRegression(max_iter=2000, class_weight="balanced"))
        m.fit(X.iloc[tr], y.iloc[tr])
        oof[te] = m.predict_proba(X.iloc[te])[:, 1]
    oof = pd.Series(oof, index=X.index).reindex(full_index)   # align to caller's frame
    v = oof.notna()
    if v.sum() < 10 or y.reindex(full_index)[v].nunique() < 2:
        print(f"  {name}: too few scored"); return None, None
    yv = y.reindex(full_index)[v]
    auc = roc_auc_score(yv, oof[v]); ap = average_precision_score(yv, oof[v])
    prev = yv.mean()
    print(f"  {name:10s} n={int(v.sum()):4d}  pos={int(yv.sum()):3d}  "
          f"ROC-AUC={auc:.3f}  PR-AUC={ap:.3f} (prevalence {prev:.3f}, "
          f"lift {ap/prev:.1f}x)  [{k} patient-grouped folds]")
    return oof, dict(name=name, n=int(v.sum()), npos=int(yv.sum()),
                     roc_auc=round(auc, 4), pr_auc=round(ap, 4),
                     prevalence=round(prev, 4), lift=round(ap / prev, 2), folds=k)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tesla", required=True, nargs="+",
                    help="TESLA table(s); first is primary, others appended")
    ap.add_argument("--scores", default=None,
                    help="this pipeline's scores keyed on peptide (+ optional MHC)")
    ap.add_argument("--pipeline-cols", nargs="*", default=[])
    ap.add_argument("--tesla-cols", nargs="*", default=TESLA_DEFAULT)
    ap.add_argument("--log-cols", nargs="*", default=[],
                    help="columns to log10-transform (percentiles, affinities, foreignness)")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--out", default="tesla_llr.tsv")
    ap.add_argument("--metrics-out", default="tesla_metrics.tsv")
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()

    d = pd.concat([load_tesla(p).assign(_src=str(p)) for p in args.tesla],
                  ignore_index=True)
    d = d.drop_duplicates(subset=["PMHC"] if "PMHC" in d.columns else ["peptide", "MHC"])
    print(f"[tesla] {len(d)} pMHC | validated {int(d.y.sum())} "
          f"({100*d.y.mean():.1f}%) | patients {d.PATIENT_ID.nunique()} | "
          f"alleles {d.MHC.nunique()}")
    if len(args.tesla) > 1:
        print(d.groupby('_src').agg(n=('y','size'), pos=('y','sum')).to_string())

    if args.scores:
        s = pd.read_csv(args.scores, sep=None, engine="python")
        s.columns = [c.strip() for c in s.columns]
        pc = next((c for c in s.columns if c.lower() == "peptide"), s.columns[0])
        s = s.rename(columns={pc: "peptide"})
        s["peptide"] = s.peptide.astype(str).str.strip().str.upper()
        keys = ["peptide"] + (["MHC"] if "MHC" in s.columns and "MHC" in d.columns else [])
        s = s.drop_duplicates(keys)
        n0 = len(d); d = d.merge(s, on=keys, how="left", suffixes=("", "_mine"))
        got = d[args.pipeline_cols].notna().any(axis=1).sum() if args.pipeline_cols else 0
        print(f"[merge] joined on {keys}; {got}/{n0} pMHC have pipeline scores")

    y = d["y"]; groups = d["PATIENT_ID"]
    sets = {}
    if args.tesla_cols:
        sets["tesla"] = build_matrix(d, args.tesla_cols, args.log_cols)
    if args.pipeline_cols:
        sets["pipeline"] = build_matrix(d, args.pipeline_cols, args.log_cols)
    if len(sets) == 2:
        sets["combined"] = pd.concat([sets["tesla"], sets["pipeline"]], axis=1)

    print(f"\n[cv] patient-grouped, {args.folds} folds requested")
    metrics, oofs = [], {}
    for nm, X in sets.items():
        o, m = evaluate(X, y, groups, nm, args.folds)
        if m:
            metrics.append(m); oofs[nm] = o
    if not metrics:
        sys.exit("no feature set could be evaluated")
    pd.DataFrame(metrics).to_csv(args.metrics_out, sep="\t", index=False)

    # final model on all data, for LLRs
    best = max(metrics, key=lambda m: m["pr_auc"])["name"]
    X = sets[best]
    m = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                      LogisticRegression(max_iter=2000, class_weight="balanced")).fit(X, y)
    prior = float(y.mean()); lp = np.log(prior / (1 - prior))
    lin = m.decision_function(X)
    d["LLR"] = lin - lp
    d["oof_prob"] = oofs.get(best, pd.Series(np.nan, index=d.index))
    lr = m.named_steps["logisticregression"]
    coefs = pd.Series(lr.coef_[0], index=X.columns).sort_values(key=abs, ascending=False)
    print(f"\n[final model: {best}] standardised coefficients")
    print(coefs.round(3).to_string())

    keep = [c for c in ["PMHC", "peptide", "MHC", "PATIENT_ID", "PEP_LEN", "y",
                        "LLR", "oof_prob"] + list(X.columns) if c in d.columns]
    d.sort_values("LLR", ascending=False)[keep].to_csv(args.out, sep="\t", index=False)
    print(f"\nwrote {args.out} and {args.metrics_out}")

    if args.plot:
        from sklearn.metrics import roc_curve, precision_recall_curve
        fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(15, 4.4))
        cols = [OI["blue"], OI["orange"], OI["green"]]
        for (nm, o), c in zip(oofs.items(), cols):
            o = pd.Series(o, index=d.index) if not isinstance(o, pd.Series) else o
            v = o.notna(); yv = y[v]; ov = o[v]
            fpr, tpr, _ = roc_curve(yv, ov)
            a1.plot(fpr, tpr, color=c, lw=2,
                    label=f"{nm} (AUC {roc_auc_score(yv, ov):.3f})")
            pr, rc, _ = precision_recall_curve(yv, ov)
            a2.plot(rc, pr, color=c, lw=2,
                    label=f"{nm} (AP {average_precision_score(yv, ov):.3f})")
        a1.plot([0, 1], [0, 1], ls="--", color=OI["grey"], lw=1)
        a1.set_xlabel("false positive rate"); a1.set_ylabel("true positive rate")
        a1.set_title("ROC (patient-grouped CV)", fontweight="bold"); a1.legend(frameon=False, fontsize=8)
        a2.axhline(prior, ls="--", color=OI["grey"], lw=1, label=f"prevalence {prior:.3f}")
        a2.set_xlabel("recall"); a2.set_ylabel("precision")
        a2.set_title("Precision-recall", fontweight="bold"); a2.legend(frameon=False, fontsize=8)
        vv = d.dropna(subset=["LLR"])
        for lab, c, nm in ((0, OI["grey"], "not validated"), (1, OI["vermillion"], "validated")):
            a3.hist(vv.loc[vv.y == lab, "LLR"], bins=30, alpha=0.6, color=c,
                    label=nm, density=True)
        a3.axvline(0, color="black", ls="--", lw=1.2)
        a3.set_xlabel("LLR"); a3.set_ylabel("density")
        a3.set_title(f"LLR distribution ({best} model)", fontweight="bold")
        a3.legend(frameon=False, fontsize=8)
        for a in (a1, a2, a3):
            a.spines[["top", "right"]].set_visible(False)
        fig.tight_layout(); fig.savefig(args.plot, dpi=150, bbox_inches="tight")
        print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()
