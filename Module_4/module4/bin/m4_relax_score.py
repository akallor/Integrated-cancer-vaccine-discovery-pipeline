#!/usr/bin/env python3
"""
m4_relax_score.py -- FastRelax + InterfaceAnalyzerMover + ShapeComplementarityFilter
on ONE predicted TCR-pMHC complex.

This is run_pyrosetta.py rewritten as a per-structure step. The uploaded script had no
CLI: base_dir="experiment", an eight-entry hardcoded subfolder list, and the interface
fixed at "DE_CA"; it looped over all eight, wrote one experiment/interface_analysis_summary.tsv
and four plots at the end. In a pipeline the loop is the channel, so this script takes
one PDB and writes one row; plotting moved to m4_interface_plots.py, which runs on the
concatenated table.

  m4_relax_score.py --pdb ranked_0.pdb --label test_pep_1 \
      [--interface DE_CA] [--relaxed-out test_pep_1_relaxed.pdb] [--out test_pep_1_energetics.tsv]

Metrics and column names are unchanged from the uploaded script, so an existing
interface_analysis_summary.tsv still parses:
  PDB_Name, Interaction_dG_(REU), BSA_(A2), Shape_Complementarity_(Sc), PackStat_Score

(The uploaded header spelled BSA with a literal superscript two; both spellings are
accepted on read by m4_interface_plots.py, and this script writes the ASCII one so the
TSV survives a non-UTF-8 locale.)

Needs PyRosetta, which is licensed and not installable from a public channel -- see
bin/README.txt and the conda profile in nextflow.config.
"""

import argparse
import os
import sys

HEADERS = ["PDB_Name", "Interaction_dG_(REU)", "BSA_(A2)",
           "Shape_Complementarity_(Sc)", "PackStat_Score"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", required=True, help="the complex to relax and score (ranked_0.pdb)")
    ap.add_argument("--label", default=None, help="row label; defaults to the PDB stem")
    ap.add_argument("--interface", default="DE_CA",
                    help="PyRosetta interface definition. TCRmodel2 output is "
                         "A=MHC, C=peptide, D/E=TCRa/b, so the TCR-vs-pMHC "
                         "interface is DE_CA (the uploaded script's hardcoded value).")
    ap.add_argument("--relaxed-out", default=None, help="where to dump the relaxed PDB")
    ap.add_argument("--out", default=None, help="one-row TSV of interface metrics")
    ap.add_argument("--init-flags", default="-relax",
                    help="flags passed to pyrosetta.init (uploaded script used '-relax')")
    ap.add_argument("--relax-cycles", type=int, default=None,
                    help="FastRelax cycles; unset keeps the PyRosetta default, as uploaded")
    args = ap.parse_args()

    if not os.path.exists(args.pdb):
        sys.exit(f"[m4_relax_score] no such file: {args.pdb}")

    label = args.label or os.path.basename(args.pdb).rsplit(".", 1)[0]
    out_tsv = args.out or f"{label}_interface_energetics.tsv"
    relaxed_out = args.relaxed_out or f"{label}_relaxed.pdb"

    import pyrosetta  # imported late so --help works without a PyRosetta licence

    print(f"[m4_relax_score] initialising PyRosetta ({args.init_flags}) ...")
    pyrosetta.init(args.init_flags)

    scorefxn = pyrosetta.get_fa_scorefxn()

    fast_relax = pyrosetta.rosetta.protocols.relax.FastRelax()
    fast_relax.set_scorefxn(scorefxn)
    fast_relax.constrain_relax_to_start_coords(True)
    if args.relax_cycles:
        fast_relax.set_cycles(args.relax_cycles)

    ia = pyrosetta.rosetta.protocols.analysis.InterfaceAnalyzerMover()
    ia.set_interface(args.interface)
    ia.set_use_tracer(False)

    # Sc via the filter class explicitly (the getter on the mover is unreliable)
    sc_filter = pyrosetta.rosetta.protocols.simple_filters.ShapeComplementarityFilter()

    print(f"[m4_relax_score] {label}: {args.pdb} (interface {args.interface})")
    pose = pyrosetta.pose_from_file(args.pdb)

    print("  -> FastRelax ...")
    fast_relax.apply(pose)
    pose.dump_pdb(relaxed_out)
    print(f"  -> relaxed PDB: {relaxed_out}")

    print("  -> interface analysis ...")
    ia.apply(pose)
    sc_value = sc_filter.report_sm(pose)

    row = [
        label,
        f"{ia.get_interface_dG():.2f}",
        f"{ia.get_interface_delta_sasa():.2f}",
        f"{sc_value:.3f}",
        f"{ia.get_interface_packstat():.3f}",
    ]

    with open(out_tsv, "w") as fh:
        fh.write("\t".join(HEADERS) + "\n")
        fh.write("\t".join(row) + "\n")

    print("\t".join(HEADERS))
    print("\t".join(row))
    print(f"[m4_relax_score] wrote {out_tsv}")


if __name__ == "__main__":
    main()
