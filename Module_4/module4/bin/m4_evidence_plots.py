#!/usr/bin/env python3
"""
m4_evidence_plots.py -- the structure arm's diagnostic figures, as the project's deck
presents them.

  m4_evidence_plots.py --evidence module4_structure_evidence.tsv \
      [--stats <id>_statistics.json...] [--stag-logits stag_logit_values_per_tcr.tsv] \
      [--outdir .]

  fig_plddt_per_model.png   per-PDB pLDDT for every ranked model of every control (deck
                            slide 15). Drawn with the 90 line marked, since "pLDDT >= 90
                            implies a very confident predicted model".
  fig_tcren_score.png       TCRen summed interface score per control, paired positive against
                            negative within each clonotype (deck slide 16).
  fig_stag_violin.png       STAG-LLM logit distribution per control as violins over the five
                            ranked models (deck slide 17). Higher = more predicted reactivity.
  fig_evidence_summary.tsv  the numbers behind the three figures, so a slide can be rebuilt
                            without re-reading the PNGs.

Two things this deliberately does not do:
  * It does not combine the panels into one score. Per the root README the arms are reported
    side by side and not collapsed, and the deck's own conclusion is that the arm is
    inconclusive for non-canonical antigens.
  * It does not draw a panel whose data is absent. A missing arm (no TCRen, no STAG) means
    that figure is skipped with a message, never drawn from zeros -- an all-zero violin
    reads as "no reactivity" rather than "not measured".
"""

import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

PLDDT_CONFIDENT = 90.0


def read_table(path):
    sep = "," if str(path).endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep)


def control_sign(row):
    """positive / negative, from whatever the samplesheet and selection recorded."""
    for col in ("selected_as", "label", "control"):
        v = str(row.get(col, "") or "").strip().lower()
        if v.startswith("pos") or v in ("1", "true"):
            return "positive"
        if v.startswith("neg") or v in ("0", "false"):
            return "negative"
    return "unknown"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--evidence", required=True, help="module4_structure_evidence.tsv")
    ap.add_argument("--stats", nargs="*", default=[],
                    help="<id>_statistics.json files, for the per-model pLDDT panel")
    ap.add_argument("--stag-logits", default=None, help="stag_logit_values_per_tcr.tsv")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    ev = read_table(args.evidence)
    if "id" not in ev.columns:
        sys.exit(f"[m4_evidence_plots] {args.evidence}: no 'id' column "
                 f"(found: {list(ev.columns)})")
    ev["control"] = ev.apply(control_sign, axis=1)

    sns.set_theme(style="whitegrid")
    written, summary_rows = [], []

    def save(name):
        plt.tight_layout()
        plt.savefig(os.path.join(args.outdir, name), dpi=300)
        plt.close()
        written.append(name)
        print(f"[m4_evidence_plots] wrote {name}")

    # ---- pLDDT per ranked model (slide 15) ----------------------------------
    plddt = []
    for path in args.stats:
        sid = os.path.basename(path)
        sid = sid[:-len("_statistics.json")] if sid.endswith("_statistics.json") else sid
        try:
            data = json.load(open(path))
        except (OSError, json.JSONDecodeError) as exc:
            print(f"[m4_evidence_plots] WARNING: {path} unreadable ({exc}); skipped")
            continue
        for key, val in data.items():
            if key.startswith("ranked_") and isinstance(val, dict) and val.get("plddt") is not None:
                plddt.append({"id": sid, "ranked_model": key,
                              "plddt": float(val["plddt"])})
    if plddt:
        pl = pd.DataFrame(plddt).merge(ev[["id", "control"]], on="id", how="left")
        plt.figure(figsize=(max(8, 1.6 * pl["id"].nunique()), 6))
        ax = sns.stripplot(data=pl, x="id", y="plddt", hue="control", s=11,
                           palette={"positive": "#0072B2", "negative": "#D55E00",
                                    "unknown": "#999999"}, dodge=False, jitter=0.12)
        ax.axhline(PLDDT_CONFIDENT, ls="--", c="gray")
        ax.text(ax.get_xlim()[1], PLDDT_CONFIDENT, "  very confident (90)",
                va="center", ha="left", size="small", c="gray")
        plt.title("Per-PDB pLDDT across TCRmodel2 ranked models")
        plt.ylabel("pLDDT")
        plt.xlabel("")
        plt.xticks(rotation=45, ha="right")
        save("fig_plddt_per_model.png")
        for sid, grp in pl.groupby("id"):
            summary_rows.append({"id": sid, "metric": "plddt",
                                 "mean": round(grp["plddt"].mean(), 3),
                                 "min": grp["plddt"].min(), "max": grp["plddt"].max(),
                                 "n": len(grp)})
    else:
        print("[m4_evidence_plots] no statistics.json given -> skipping the pLDDT panel")

    # ---- TCRen interface score per control (slide 16) -----------------------
    score_col = next((c for c in ("tcren_score_sum", "tcren_score_mean") if c in ev.columns), None)
    if score_col and pd.to_numeric(ev[score_col], errors="coerce").notna().any():
        t = ev[["id", "control", score_col]].copy()
        t[score_col] = pd.to_numeric(t[score_col], errors="coerce")
        t = t.dropna(subset=[score_col])
        plt.figure(figsize=(max(8, 1.4 * len(t)), 6))
        sns.barplot(data=t, x="id", y=score_col, hue="control",
                    palette={"positive": "#0072B2", "negative": "#D55E00",
                             "unknown": "#999999"})
        plt.title("TCRen summed interface score per control "
                  "(statistical potential, not a free energy)")
        plt.ylabel("Summed TCRen score over interface contacts")
        plt.xlabel("")
        plt.xticks(rotation=45, ha="right")
        save("fig_tcren_score.png")
        for _, r in t.iterrows():
            summary_rows.append({"id": r["id"], "metric": score_col,
                                 "mean": r[score_col], "min": r[score_col],
                                 "max": r[score_col], "n": 1})
    else:
        print("[m4_evidence_plots] no TCRen score in the evidence table -> skipping that panel")

    # ---- STAG-LLM logit violins (slide 17) ----------------------------------
    if args.stag_logits and os.path.exists(args.stag_logits) \
            and os.path.getsize(args.stag_logits) > 0:
        st = read_table(args.stag_logits)
        if "Model" in st.columns and "Logit score" in st.columns:
            st = st.rename(columns={"Model": "id", "Logit score": "logit"})
            st["logit"] = pd.to_numeric(st["logit"], errors="coerce")
            st = st.dropna(subset=["logit"]).merge(ev[["id", "control"]], on="id", how="left")
            st["control"] = st["control"].fillna("unknown")
            if len(st):
                plt.figure(figsize=(max(8, 1.6 * st["id"].nunique()), 6))
                sns.violinplot(data=st, x="id", y="logit", hue="control", cut=0,
                               density_norm="width",
                               palette={"positive": "#0072B2", "negative": "#D55E00",
                                        "unknown": "#999999"})
                sns.stripplot(data=st, x="id", y="logit", color="black", s=4, alpha=0.6)
                plt.axhline(0.0, ls="--", c="gray")
                plt.title("STAG-LLM logit distribution over ranked models "
                          "(higher = more predicted reactivity)")
                plt.ylabel("STAG-LLM logit")
                plt.xlabel("")
                plt.xticks(rotation=45, ha="right")
                save("fig_stag_violin.png")
                for sid, grp in st.groupby("id"):
                    summary_rows.append({"id": sid, "metric": "stag_logit",
                                         "mean": round(grp["logit"].mean(), 4),
                                         "min": round(grp["logit"].min(), 4),
                                         "max": round(grp["logit"].max(), 4), "n": len(grp)})
            else:
                print("[m4_evidence_plots] STAG table matches no evidence row -> skipping violins")
        else:
            print(f"[m4_evidence_plots] {args.stag_logits} has no Model/'Logit score' columns "
                  "-> skipping violins")
    else:
        print("[m4_evidence_plots] no STAG logits given -> skipping the violin panel")

    if summary_rows:
        pd.DataFrame(summary_rows).to_csv(
            os.path.join(args.outdir, "fig_evidence_summary.tsv"), sep="\t", index=False)
        written.append("fig_evidence_summary.tsv")

    print(f"[m4_evidence_plots] {len([w for w in written if w.endswith('.png')])} figure(s) "
          f"in {args.outdir}: {', '.join(written) or 'none'}")


if __name__ == "__main__":
    main()
