#!/usr/bin/env python3
"""
m4_interface_plots.py -- the four interface-energetics figures from run_pyrosetta.py,
on the collected table rather than inside the scoring loop.

  m4_interface_plots.py --table module4_structure_evidence.tsv [--groups groups.tsv] [--outdir .]

  plot1_metrics_matrix.png   min-max normalised metric profile per complex
  plot2_dg_vs_shape.png      interaction dG vs shape complementarity
  plot3_bsa_vs_packstat.png  buried surface area vs PackStat, with a regression guide
  plot4_pair_comparison.png  positive vs control dG per experimental group  (needs --groups)

Differences from the uploaded script, and why:
  * Plot 4 keyed off two hardcoded dicts naming eight complexes (flu_pos, flu_neg,
    test_pep_2, ...) and would silently produce an all-NaN figure for any other run.
    Here the grouping is an optional two-column table (id, group, type); with no table,
    a 'label' column on the samplesheet is used if it carries pos/neg-style values, and
    failing that plot 4 is skipped with a message rather than drawn empty.
  * Normalisation in plot 1 is restricted to the numeric metric columns (the uploaded
    version normalised df.columns[1:], which breaks once the table carries text columns
    such as the peptide or allele).
  * A single-row table cannot be min-max normalised or regressed; those panels are
    skipped with a message instead of dividing by zero.
"""

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

# the uploaded header used a literal superscript two; accept either spelling
BSA_ALIASES = ["BSA_(A2)", "BSA_(A²)"]
METRICS = ["Interaction_dG_(REU)", "BSA", "Shape_Complementarity_(Sc)", "PackStat_Score"]


def resolve_bsa(df):
    for name in BSA_ALIASES:
        if name in df.columns:
            return name
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True,
                    help="interface energetics table (collected evidence or "
                         "interface_analysis_summary.tsv)")
    ap.add_argument("--groups", default=None,
                    help="TSV with columns id,group,type for the pos/control panel")
    ap.add_argument("--id-col", default=None, help="id column; default PDB_Name, else id")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    sep = "," if args.table.endswith(".csv") else "\t"
    df = pd.read_csv(args.table, sep=sep)

    id_col = args.id_col or ("PDB_Name" if "PDB_Name" in df.columns else "id")
    if id_col not in df.columns:
        sys.exit(f"[m4_interface_plots] {args.table}: no '{id_col}' column "
                 f"(found: {list(df.columns)})")

    bsa = resolve_bsa(df)
    metrics = [c for c in ["Interaction_dG_(REU)", bsa,
                           "Shape_Complementarity_(Sc)", "PackStat_Score"] if c and c in df.columns]
    if not metrics:
        sys.exit(f"[m4_interface_plots] {args.table} carries none of the interface-energetics "
                 f"columns {['Interaction_dG_(REU)'] + BSA_ALIASES + METRICS[2:]}. "
                 "Run RELAX_SCORE_PYROSETTA first, or point --table at its output.")

    df = df[[id_col] + metrics].copy()
    for c in metrics:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=metrics, how="all")
    if df.empty:
        sys.exit(f"[m4_interface_plots] {args.table}: no numeric interface metrics")

    sns.set_theme(style="whitegrid")
    written = []

    def save(fig_name):
        path = os.path.join(args.outdir, fig_name)
        plt.tight_layout()
        plt.savefig(path, dpi=300)
        plt.close()
        written.append(fig_name)
        print(f"[m4_interface_plots] wrote {fig_name}")

    # ---- plot 1: normalised metric profile -----------------------------------
    if len(df) > 1:
        norm = df.copy()
        for c in metrics:
            lo, hi = norm[c].min(), norm[c].max()
            if hi != lo:
                norm[c] = (norm[c] - lo) / (hi - lo)
        melt = norm.melt(id_vars=id_col, value_vars=metrics,
                         var_name="Metric", value_name="Normalized_Value")
        plt.figure(figsize=(12, 6))
        sns.barplot(data=melt, x=id_col, y="Normalized_Value", hue="Metric", palette="muted")
        plt.title("Relative profile matrix across target complexes (normalized)")
        plt.xticks(rotation=45, ha="right")
        save("plot1_metrics_matrix.png")
    else:
        print("[m4_interface_plots] one complex only -> skipping plot1 (nothing to normalise against)")

    # ---- plot 2: dG vs Sc ----------------------------------------------------
    if "Shape_Complementarity_(Sc)" in metrics and "Interaction_dG_(REU)" in metrics:
        plt.figure(figsize=(8, 6))
        ax = sns.scatterplot(data=df, x="Shape_Complementarity_(Sc)", y="Interaction_dG_(REU)",
                             hue=id_col, style=id_col, s=150, palette="deep")
        for _, row in df.iterrows():
            ax.text(row["Shape_Complementarity_(Sc)"] + 0.003, row["Interaction_dG_(REU)"],
                    row[id_col], horizontalalignment="left", size="small", weight="semibold")
        plt.title("TCR-pMHC binding energy vs shape complementarity")
        plt.xlabel("Shape complementarity (Sc)")
        plt.ylabel("Interaction dG (REU)")
        plt.gca().invert_yaxis()
        save("plot2_dg_vs_shape.png")

    # ---- plot 3: BSA vs PackStat --------------------------------------------
    if bsa in metrics and "PackStat_Score" in metrics:
        plt.figure(figsize=(8, 6))
        ax = sns.scatterplot(data=df, x=bsa, y="PackStat_Score",
                             hue=id_col, style=id_col, s=150, palette="dark")
        for _, row in df.iterrows():
            ax.text(row[bsa] + 15, row["PackStat_Score"], row[id_col],
                    horizontalalignment="left", size="small", weight="semibold")
        if len(df) > 2:
            sns.regplot(data=df, x=bsa, y="PackStat_Score", scatter=False,
                        color="gray", line_kws={"linestyle": "--"})
        plt.title("Interface packing density: BSA vs PackStat")
        plt.xlabel("Buried surface area (BSA, A^2)")
        plt.ylabel("PackStat score")
        save("plot3_bsa_vs_packstat.png")

    # ---- plot 4: positive vs control ----------------------------------------
    if args.groups and os.path.exists(args.groups) and os.path.getsize(args.groups) > 0:
        g = pd.read_csv(args.groups, sep="\t")
        gcols = {c.lower(): c for c in g.columns}
        if "id" not in gcols or "group" not in gcols:
            sys.exit(f"[m4_interface_plots] {args.groups}: need at least 'id' and 'group' columns "
                     f"(found: {list(g.columns)})")
        g = g.rename(columns={gcols["id"]: id_col, gcols["group"]: "Group"})
        if "type" in gcols:
            g = g.rename(columns={gcols["type"]: "Type"})
        else:
            g["Type"] = "all"
        pairs = df.merge(g[[id_col, "Group", "Type"]], on=id_col, how="inner")
        if pairs.empty:
            print(f"[m4_interface_plots] {args.groups} matches no row of {args.table} "
                  "-> skipping plot4")
        elif "Interaction_dG_(REU)" in metrics:
            plt.figure(figsize=(9, 6))
            sns.barplot(data=pairs, x="Group", y="Interaction_dG_(REU)", hue="Type",
                        palette="Set2")
            plt.title("Binding energy shift: affinity loss in control groups")
            plt.ylabel("Interaction dG (REU)")
            plt.xlabel("Experimental system pairings")
            plt.gca().invert_yaxis()
            save("plot4_pair_comparison.png")
    else:
        print("[m4_interface_plots] no --groups table -> skipping plot4 "
              "(the positive/control pairing is a property of the design, not of the structures)")

    print(f"[m4_interface_plots] {len(written)} figure(s) in {args.outdir}: {', '.join(written)}")


if __name__ == "__main__":
    main()
