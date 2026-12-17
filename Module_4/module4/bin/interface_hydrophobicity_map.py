#!/usr/bin/env python3
"""
Interface hydrophobicity map for a TCR-pMHC complex
===================================================

Input : one TCRmodel2 (or AF3 / Boltz-2) complex .pdb/.cif with chains for
        MHC, peptide, TCR-alpha, TCR-beta.
Output: for the pMHC<->TCR interface -
          * <stem>_interface_contacts.tsv   inter-chain contacts + KD values
          * <stem>_hydrophobicity.png        per-residue KD heatmap of interface
          * <stem>_colour_by_hydrophobicity.pml  PyMOL script (also loads in
            ChimeraX via `open ...pml` / runnable logic; RasMol: see .tsv)

Interface = any residue on the TCR side within `--cutoff` A (heavy-atom min
distance, default 5.0) of any residue on the pMHC side, and vice-versa.
Hydrophobicity = Kyte-Doolittle per residue; the map also reports a pairwise
"interface hydrophobicity product" (KD_i * KD_j) to highlight hydrophobic
patches across the synapse.

Run:
  python interface_hydrophobicity.py complex.pdb \
      --mhc-chains A --peptide-chains C --tcr-chains D E --cutoff 5.0
Chain IDs vary by modeller; inspect once with `--list-chains`.
"""
from __future__ import annotations
import argparse, os, sys, itertools
import numpy as np

KD = {  # Kyte-Doolittle hydropathy
 'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,
 'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,
 'Y':-1.3,'V':4.2}
THREE2ONE = {
 'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
 'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
 'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def load_structure(path):
    from Bio.PDB import PDBParser, MMCIFParser
    parser = MMCIFParser(QUIET=True) if path.lower().endswith(".cif") else PDBParser(QUIET=True)
    return parser.get_structure("cx", path)[0]  # first model

def residue_atoms(chain):
    """yield (resid_tuple, resname1, list_of_heavyatom_coords)"""
    for res in chain:
        if res.id[0] != " ":            # skip HETATM/water
            continue
        rn = THREE2ONE.get(res.resname.strip().upper())
        if rn is None:
            continue
        coords = [a.coord for a in res if a.element != "H"]
        if coords:
            yield (res.id[1], res.id[2].strip()), rn, np.array(coords)

def min_dist(a, b):
    # a: (na,3), b:(nb,3) -> min pairwise euclidean
    d = np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1))
    return d.min()

def collect(model, chain_ids):
    out = []
    for cid in chain_ids:
        if cid not in [c.id for c in model]:
            sys.exit(f"chain '{cid}' not in structure; chains present: {[c.id for c in model]}")
        for (num, ins), aa, coords in residue_atoms(model[cid]):
            out.append(dict(chain=cid, resnum=num, ins=ins, aa=aa, coords=coords,
                            kd=KD[aa]))
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdb")
    ap.add_argument("--mhc-chains", nargs="+", default=["A"])
    ap.add_argument("--peptide-chains", nargs="+", default=["C"])
    ap.add_argument("--tcr-chains", nargs="+", default=["D", "E"])
    ap.add_argument("--cutoff", type=float, default=5.0)
    ap.add_argument("--list-chains", action="store_true")
    args = ap.parse_args()

    model = load_structure(args.pdb)
    if args.list_chains:
        for c in model:
            n = sum(1 for r in c if r.id[0] == " ")
            print(f"chain {c.id}: {n} residues")
        return

    pmhc = collect(model, args.mhc_chains + args.peptide_chains)  # antigen side
    tcr  = collect(model, args.tcr_chains)                        # receptor side

    # inter-side contacts
    rows = []
    for i, r in enumerate(pmhc):
        for s in tcr:
            d = min_dist(r["coords"], s["coords"])
            if d <= args.cutoff:
                rows.append(dict(
                    pmhc_chain=r["chain"], pmhc_res=f"{r['aa']}{r['resnum']}{r['ins']}",
                    pmhc_kd=r["kd"],
                    tcr_chain=s["chain"], tcr_res=f"{s['aa']}{s['resnum']}{s['ins']}",
                    tcr_kd=s["kd"], min_dist=round(float(d), 2),
                    kd_product=round(r["kd"] * s["kd"], 2)))
    if not rows:
        sys.exit("no inter-chain contacts within cutoff — check chain assignments / cutoff")

    import pandas as pd
    df = pd.DataFrame(rows).sort_values("min_dist")
    stem = os.path.splitext(os.path.basename(args.pdb))[0]
    df.to_csv(f"{stem}_interface_contacts.tsv", sep="\t", index=False)

    # interface residue sets (unique)
    def uniq(side, chain_k, res_k, kd_k):
        seen = {}
        for _, r in df.iterrows():
            seen[(r[chain_k], r[res_k])] = r[kd_k]
        return seen
    pmhc_if = uniq("pmhc", "pmhc_chain", "pmhc_res", "pmhc_kd")
    tcr_if  = uniq("tcr", "tcr_chain", "tcr_res", "tcr_kd")

    # ---- heatmap: pMHC interface residues (rows) x TCR interface residues (cols),
    #      cell = kd_product where in contact, else NaN
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    prows = list(pmhc_if); pcols = list(tcr_if)
    M = np.full((len(prows), len(pcols)), np.nan)
    ri = {k: i for i, k in enumerate(prows)}; ci = {k: i for i, k in enumerate(pcols)}
    for _, r in df.iterrows():
        M[ri[(r.pmhc_chain, r.pmhc_res)], ci[(r.tcr_chain, r.tcr_res)]] = r.kd_product
    fig, ax = plt.subplots(figsize=(max(5, .5 * len(pcols) + 3), max(4, .4 * len(prows) + 2)))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-20, vmax=20, aspect="auto")
    ax.set_xticks(range(len(pcols))); ax.set_xticklabels([f"{c}:{r}" for c, r in pcols], rotation=90, fontsize=7)
    ax.set_yticks(range(len(prows))); ax.set_yticklabels([f"{c}:{r}" for c, r in prows], fontsize=7)
    ax.set_xlabel("TCR interface residues"); ax.set_ylabel("pMHC interface residues")
    ax.set_title(f"{stem}: interface KD product (red = hydrophobic\u00b7hydrophobic patch)", fontsize=9)
    fig.colorbar(im, fraction=0.03, pad=0.02, label="KD(i)\u00d7KD(j)")
    fig.tight_layout(); fig.savefig(f"{stem}_hydrophobicity.png", dpi=150); plt.close(fig)

    # ---- PyMOL script
    def sel(chain_res):  # {(chain,res)->kd}
        return chain_res
    pml = [f"load {os.path.abspath(args.pdb)}, {stem}",
           "hide everything", "show cartoon", "bg_color white",
           "set cartoon_transparency, 0.35",
           "color grey80"]
    # spectrum-colour interface residues by KD via b-factor trick
    pml.append("# write Kyte-Doolittle KD into b-factor for interface residues, then spectrum")
    sel_terms = []
    for (ch, res), kd in {**pmhc_if, **tcr_if}.items():
        resi = "".join(c for c in res[1:] if c.isdigit())        # numeric resi, e.g. 104
        pml.append(f"alter (chain {ch} and resi {resi}), b={kd}")
        sel_terms.append(f"(chain {ch} and resi {resi})")
    interface_sel = " or ".join(sel_terms)
    pml += [f"select interface, ({interface_sel})",
            "show sticks, interface",
            # KD ranges roughly -4.5..+4.5; fix the ramp so colours are comparable across complexes
            "spectrum b, blue_white_red, interface, minimum=-4.5, maximum=4.5",
            "rebuild",
            "orient interface",
            f"# interface = pMHC {args.mhc_chains}+{args.peptide_chains} vs TCR {args.tcr_chains}",
            "# red = hydrophobic (KD>0), blue = hydrophilic (KD<0)",
            f"save {stem}_interface.pse"]
    with open(f"{stem}_colour_by_hydrophobicity.pml", "w") as fh:
        fh.write("\n".join(pml) + "\n")

    # ---- console
    net_if = np.nansum(list(pmhc_if.values())) + np.nansum(list(tcr_if.values()))
    print(f"[{stem}] contacts={len(df)}  pMHC interface residues={len(pmhc_if)}  "
          f"TCR interface residues={len(tcr_if)}")
    print(f"  mean interface KD (pMHC side)={np.mean(list(pmhc_if.values())):+.2f}  "
          f"(TCR side)={np.mean(list(tcr_if.values())):+.2f}")
    print(f"  wrote {stem}_interface_contacts.tsv, {stem}_hydrophobicity.png, "
          f"{stem}_colour_by_hydrophobicity.pml")


if __name__ == "__main__":
    main()
