#!/usr/bin/env python3
"""
m4_collect.py -- assemble Module_4's structure-arm evidence table.

One row per modelled (clonotype, peptide, allele) triple, joining

  * the TCRen interface score (this arm's scoring step) from m4_tcren_score.py;
  * TCRmodel2 statistics.json  -- ranking_confidence, plddt, ptm, iptm,
    tcr-pmhc_iptm, cdr3a/cdr3b pLDDT and IpLDDT for ranked_0 (and the per-model
    values for the rest), plus the pMHC/TCR template PDBs it picked;
  * the PyRosetta interface-QC row (dG, BSA, Sc, PackStat) from m4_relax_score.py, when
    that optional arm ran;
  * the contact-map metrics from interface_hydrophobicity.py;
  * STAG-LLM logit scores, where that arm ran;
  * the samplesheet, so peptide, allele, CDR3s and label travel with the scores.

  m4_collect.py --stats *_statistics.json --tcren *_tcren_summary.tsv \
      --energetics *_interface_energetics.tsv \
      --contact-metrics *_interface_metrics.tsv [--stag-logits stag_logit_values_per_tcr.tsv] \
      [--pairs resolved_pairs.csv] --out module4_structure_evidence.tsv

Per the README, the arms are reported side by side and NOT collapsed into one call:
this table is per-arm evidence plus pLDDT as model confidence, and deliberately has
no combined score column.
"""

import argparse
import json
import os
import sys

import pandas as pd

RANKED0 = "ranked_0"


def stem_id(path, suffix):
    base = os.path.basename(path)
    return base[: -len(suffix)] if base.endswith(suffix) else base.rsplit(".", 1)[0]


def read_stats(paths):
    rows = []
    for path in paths:
        sid = stem_id(path, "_statistics.json")
        try:
            with open(path) as fh:
                data = json.load(fh)
        except (OSError, json.JSONDecodeError) as exc:
            print(f"[m4_collect] WARNING: {path} unreadable ({exc}); skipped")
            continue
        row = {"id": sid}
        top = data.get(RANKED0, {})
        for key in ("ranking_confidence", "plddt", "ptm", "iptm", "tcr-pmhc_iptm",
                    "cdr3a_plddt", "cdr3b_plddt", "IpLDDT"):
            if key in top:
                row[key] = top[key]
        ranked = sorted(k for k in data if k.startswith("ranked_"))
        row["n_models"] = len(ranked)
        plddts = [data[k].get("plddt") for k in ranked if isinstance(data[k], dict)
                  and data[k].get("plddt") is not None]
        if plddts:
            row["plddt_mean_over_models"] = round(sum(plddts) / len(plddts), 3)
            row["plddt_min_over_models"] = min(plddts)
        for tkey in ("pmhc_tmplts", "tcra_tmplts", "tcrb_tmplts"):
            if data.get(tkey):
                row[tkey] = ";".join(str(t) for t in data[tkey])
        rows.append(row)
    return pd.DataFrame(rows)


def read_tables(paths, id_from):
    """Concatenate one-row TSVs, deriving 'id' from the given column or the filename."""
    frames = []
    for path in paths:
        try:
            t = pd.read_csv(path, sep="\t")
        except (OSError, pd.errors.EmptyDataError) as exc:
            print(f"[m4_collect] WARNING: {path} unreadable ({exc}); skipped")
            continue
        if t.empty:
            continue
        if id_from and id_from in t.columns:
            t = t.rename(columns={id_from: "id"})
        if "id" not in t.columns:
            t.insert(0, "id", stem_id(path, ""))
        t["id"] = t["id"].astype(str)
        frames.append(t)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stats", nargs="*", default=[], help="<id>_statistics.json from TCRmodel2")
    ap.add_argument("--tcren", nargs="*", default=[],
                    help="<id>_tcren_summary.tsv from m4_tcren_score.py (this arm's score)")
    ap.add_argument("--energetics", nargs="*", default=[],
                    help="<id>_interface_energetics.tsv from m4_relax_score.py (interface QC)")
    ap.add_argument("--contact-metrics", nargs="*", default=[],
                    help="<id>_interface_metrics.tsv from interface_hydrophobicity.py")
    ap.add_argument("--stag-logits", default=None, help="stag_logit_values_per_tcr.tsv")
    ap.add_argument("--pairs", default=None, help="the resolved samplesheet")
    ap.add_argument("--out", default="module4_structure_evidence.tsv")
    args = ap.parse_args()

    stats = read_stats(args.stats)
    tcren = read_tables(args.tcren, None)
    energ = read_tables(args.energetics, "PDB_Name")
    contacts = read_tables(args.contact_metrics, "label")

    parts = [p for p in (stats, tcren, energ, contacts) if not p.empty]
    if not parts:
        sys.exit("[m4_collect] nothing to collect: no statistics.json, no TCRen score, "
                 "no interface QC and no contact metrics were given")

    df = parts[0]
    for part in parts[1:]:
        df = df.merge(part, on="id", how="outer", suffixes=("", "_dup"))
    df = df.drop(columns=[c for c in df.columns if c.endswith("_dup")])

    # 'structure' from interface_hydrophobicity.py is the staged PDB stem; redundant here
    df = df.drop(columns=[c for c in ("structure",) if c in df.columns])

    if args.stag_logits and os.path.exists(args.stag_logits) \
            and os.path.getsize(args.stag_logits) > 0:
        stag = pd.read_csv(args.stag_logits, sep="\t")
        if "Model" in stag.columns and "Logit score" in stag.columns:
            agg = (stag.groupby("Model")["Logit score"]
                   .agg(stag_logit_mean="mean", stag_logit_max="max", stag_n_models="size")
                   .reset_index().rename(columns={"Model": "id"}))
            agg["id"] = agg["id"].astype(str)
            df = df.merge(agg, on="id", how="left")
        else:
            print(f"[m4_collect] WARNING: {args.stag_logits} has no Model/'Logit score' "
                  "columns; STAG scores not joined")

    if args.pairs and os.path.exists(args.pairs):
        sep = "\t" if args.pairs.endswith((".tsv", ".txt")) else ","
        pairs = pd.read_csv(args.pairs, sep=sep, dtype=str)
        keep = [c for c in ("id", "tcr_id", "cdr3a", "cdr3b", "peptide", "allele", "label",
                            "selected_as", "seq_percentile_mean", "seq_arm_agreement",
                            "is_positive_control")
                if c in pairs.columns]
        if "id" in keep:
            df = pairs[keep].merge(df, on="id", how="right")

    front = [c for c in ("id", "tcr_id", "peptide", "allele", "selected_as", "label",
                         "cdr3a", "cdr3b")
             if c in df.columns]
    df = df[front + [c for c in df.columns if c not in front]]
    df = df.sort_values("id") if "id" in df.columns else df

    df.to_csv(args.out, sep="\t", index=False)

    have = lambda col: int(df[col].notna().sum()) if col in df.columns else 0
    print(f"[m4_collect] {len(df)} complex/complexes -> {args.out}")
    print(f"  pLDDT (ranked_0)      : {have('plddt')}")
    print(f"  TCRen interface score : {have('tcren_score_sum')}")
    print(f"  interface dG (QC only): {have('Interaction_dG_(REU)')}")
    print(f"  contact metrics       : {have('contacts_total')}")
    print(f"  STAG-LLM logit        : {have('stag_logit_mean')}")


if __name__ == "__main__":
    main()
