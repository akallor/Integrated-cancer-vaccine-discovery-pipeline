#!/usr/bin/env python3
"""
m4_tcren_score.py -- wrap TCRen, the scoring step of Module 4's structure arm.

TCRen is a residue-level statistical contact potential fitted on TCR-pMHC structures. It is
what the project's deck names for this step (slide 11, "Computed the interface [score] and
packing surface interactions"), and it is benchmarked on exactly the question this arm asks
-- does this TCR recognise this peptide -- with a median cognate-epitope rank of 19%
leave-one-out and ROC AUC around 0.7.

  m4_tcren_score.py --pdb complex.pdb --id test_pep_1 --potential original_tcren \
      [--peptides pep.txt] [--mhc-chains A] [--peptide-chains C] [--tcr-chains D E] \
      [--out <tsv>] [--contacts-out <tsv>] [--cache-dir <dir>] [--tcren <executable>]

ON NAMING. This does NOT compute a ddG, and neither does the PyRosetta step. TCRen's output
is a statistical-potential ranking score; a ddG is the effect of a *mutation*, which nothing
in this module computes. The deck's "summed ddG over sequence" is this score summed over the
interface residues, so the column here is `tcren_score_sum`, not a ddG. Lower is a more
favourable predicted interface, as in the published potential.

ON THE POTENTIAL MATRIX. --potential is REQUIRED and deliberately has no default. The
package ships several (native141226, released_tcren2, original_tcren, karnaukhov2022) and
only the archived `original_tcren` corresponds to the published benchmark above. An unpinned
matrix makes scores incomparable between runs, so this script refuses to guess one.

ON NETWORK. TCRen fetches reference assets on first use. Point --cache-dir at a writable,
persistent directory (the Nextflow process passes params.tcren_cache) so a run on a cluster
node without egress reuses an already-populated cache instead of failing mid-pipeline.

>>> INFERRED <<< No TCRen wrapper was uploaded with the Module 4 scripts, so the invocation
below is this script's reading of the package's CLI, not a transcription of a working call.
Check the two lines marked `# TCREN IFACE` against your installed version before the first
real run; both are overridable with --tcren and --extra so a mismatch does not need a
code change.
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys

SUMMARY_COLUMNS = ["id", "tcren_score_sum", "tcren_score_mean", "tcren_n_contacts",
                   "tcren_potential", "tcren_version"]


def run(cmd, cwd=None, env=None):
    print(f"[m4_tcren_score] $ {' '.join(cmd)}")
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", required=True, help="the modelled complex (ranked_0.pdb)")
    ap.add_argument("--id", required=True, help="job id; the row label")
    ap.add_argument("--potential", required=True,
                    help="TCRen potential matrix to pin, e.g. original_tcren")
    ap.add_argument("--peptides", default=None,
                    help="candidate peptide list to rank against this template")
    ap.add_argument("--mhc-chains", nargs="+", default=["A"])
    ap.add_argument("--peptide-chains", nargs="+", default=["C"])
    ap.add_argument("--tcr-chains", nargs="+", default=["D", "E"])
    ap.add_argument("--out", default=None, help="one-row summary TSV")
    ap.add_argument("--contacts-out", default=None, help="per-contact table")
    ap.add_argument("--cache-dir", default=None, help="writable cache for TCRen's assets")
    ap.add_argument("--tcren", default="tcren", help="the TCRen executable")
    ap.add_argument("--extra", default="", help="extra arguments passed through verbatim")
    args = ap.parse_args()

    if not os.path.exists(args.pdb):
        sys.exit(f"[m4_tcren_score] no such file: {args.pdb}")

    out_tsv = args.out or f"{args.id}_tcren_summary.tsv"
    contacts_out = args.contacts_out or f"{args.id}_tcren_contacts.tsv"

    if shutil.which(args.tcren) is None:
        sys.exit(f"[m4_tcren_score] '{args.tcren}' is not on PATH.\n"
                 "  TCRen installs with `pip install tcren` (CPU only). It is licensed for\n"
                 "  academic and non-commercial research; commercial use needs a signed\n"
                 "  licence. Nothing is scored without it: a fabricated interface score\n"
                 "  would be indistinguishable from a real one in the evidence table.")

    env = dict(os.environ)
    if args.cache_dir:
        os.makedirs(args.cache_dir, exist_ok=True)
        # TCRen fetches reference assets on first use; keep them out of $HOME so a task on a
        # read-only or ephemeral home directory does not re-download or fail
        env["TCREN_CACHE"] = os.path.abspath(args.cache_dir)
        env["XDG_CACHE_HOME"] = os.path.abspath(args.cache_dir)

    ver = run([args.tcren, "--version"], env=env)
    version = (ver.stdout or ver.stderr).strip().splitlines()[-1] if ver.stdout or ver.stderr else "unknown"

    # TCREN IFACE: subcommand and flag names, to check against your installed version
    cmd = [args.tcren, "score",
           "--structure", args.pdb,
           "--potential", args.potential,
           "--mhc-chains", ",".join(args.mhc_chains),
           "--peptide-chains", ",".join(args.peptide_chains),
           "--tcr-chains", ",".join(args.tcr_chains),
           "--contacts-out", contacts_out]
    if args.peptides:
        cmd += ["--peptides", args.peptides]
    if args.extra:
        cmd += args.extra.split()

    proc = run(cmd, env=env)
    print(proc.stdout)
    if proc.returncode != 0:
        sys.exit(f"[m4_tcren_score] {args.tcren} failed (exit {proc.returncode}):\n"
                 f"{proc.stderr.strip()[:2000]}\n"
                 "  If the subcommand or a flag is wrong for your version, correct the line\n"
                 "  marked `# TCREN IFACE` in this script or pass --extra; the wrapper's CLI\n"
                 "  is inferred, since no TCRen invocation was supplied with the module.")

    # TCREN IFACE: the per-contact table is the documented artefact; the summary is derived
    # from it here rather than parsed out of stdout, which is not a stable interface.
    if not os.path.exists(contacts_out):
        sys.exit(f"[m4_tcren_score] {args.tcren} reported success but wrote no {contacts_out}. "
                 "Check --contacts-out against your version's flag name.")

    scores = []
    with open(contacts_out, newline="") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        first = sample.splitlines()[0] if sample.splitlines() else ""
        reader = csv.DictReader(fh, delimiter="\t" if "\t" in first else ",")
        cols = {c.lower(): c for c in (reader.fieldnames or [])}
        score_col = next((cols[c] for c in ("tcren_score", "score", "energy", "potential")
                          if c in cols), None)
        if not score_col:
            sys.exit(f"[m4_tcren_score] {contacts_out} has no recognisable score column "
                     f"(found: {reader.fieldnames}). Not guessing which column is the score.")
        for row in reader:
            try:
                scores.append(float(row[score_col]))
            except (TypeError, ValueError):
                continue

    if not scores:
        sys.exit(f"[m4_tcren_score] {contacts_out} carries no numeric scores; refusing to "
                 "report a 0 interface score, which would read as a neutral interface.")

    total = sum(scores)
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(SUMMARY_COLUMNS) + "\n")
        fh.write("\t".join([args.id, f"{total:.6f}", f"{total / len(scores):.6f}",
                            str(len(scores)), args.potential, version]) + "\n")

    print(f"[m4_tcren_score] {args.id}: summed interface score {total:.6f} over "
          f"{len(scores)} contact(s), potential={args.potential} -> {out_tsv}")


if __name__ == "__main__":
    main()
