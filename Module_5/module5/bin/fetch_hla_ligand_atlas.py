#!/usr/bin/env python3
"""
Fetch an HLA Ligand Atlas release and write the peptide table ligand_atlas_distance.py reads.

Generalised from the uploaded get_hla_ligand.py, which streamed
hla-ligand-atlas.org/rel/2020.12/peptides.tsv.gz into pandas and grepped a single
sequence (its query string was still the YOUR_SEQUENCE_HERE placeholder). Here the
release is a parameter and the whole table is written out, because ATLAS_DISTANCE scans
every candidate against the full class-I and class-II tracks rather than looking one
peptide up.

The class column is carried through untouched. ligand_atlas_distance.py keeps the two
tracks strictly separate and never pools them -- a 9-mer scored against class-II ligands
would be compared with windows of a different presentation mechanism -- so dropping or
collapsing the class annotation here would silently change what the distance means.

Needs network. Point --out at a stable path and use the pipeline's storeDir cache, or
supply the release yourself with --atlas and skip this step entirely.
"""
from __future__ import annotations
import argparse
import sys

import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default="2020.12",
                    help="Atlas release directory name (default: 2020.12)")
    ap.add_argument("--base-url", default="http://hla-ligand-atlas.org/rel",
                    help="release root; <base-url>/<release>/<file> is fetched")
    ap.add_argument("--file", default="peptides.tsv.gz",
                    help="file within the release (default: peptides.tsv.gz)")
    ap.add_argument("--url", default=None,
                    help="full URL, overriding --base-url/--release/--file")
    ap.add_argument("--out", default="hla_ligand_atlas.tsv")
    ap.add_argument("--min-len", type=int, default=8,
                    help="drop ligands shorter than this (default: 8)")
    args = ap.parse_args()

    url = args.url or f"{args.base_url.rstrip('/')}/{args.release}/{args.file}"
    print(f"[fetch] {url}")
    try:
        at = pd.read_csv(url, sep="\t")
    except Exception as exc:                       # network, 404, bad release name
        sys.exit(f"could not read the Atlas release: {exc}")

    at.columns = [c.strip() for c in at.columns]
    scol = next((c for c in ("peptide_sequence", "peptide", "sequence")
                 if c in at.columns), None)
    if scol is None:
        sys.exit(f"no peptide column in the release; got {list(at.columns)}")
    at[scol] = at[scol].astype(str).str.strip().str.upper()
    n0 = len(at)
    at = at[at[scol].str.len() >= args.min_len].drop_duplicates(scol)
    print(f"[fetch] {n0} rows -> {len(at)} unique ligands of length >= {args.min_len}")

    ccol = next((c for c in at.columns if "class" in c.lower()), None)
    if ccol:
        print(at.groupby(ccol)[scol].size().to_string())
    else:
        print("[fetch] no class column in this release; ligand_atlas_distance.py will "
              "infer class I/II by length (--class1-maxlen)", file=sys.stderr)

    at.to_csv(args.out, sep="\t", index=False)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
