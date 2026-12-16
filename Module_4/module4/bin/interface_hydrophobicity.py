#!/usr/bin/env python3
"""
TCR-pMHC interface analysis: CDR3-focused contact maps + unambiguous metrics
============================================================================

Input : a TCRmodel2 / AF3 / Boltz complex (.pdb/.cif) with chains for MHC,
        peptide, TCR-alpha, TCR-beta.

Outputs (per structure, stem = input filename):
  <stem>_interface_contacts.tsv   every inter-side residue contact + properties
  <stem>_interface_full.png       pMHC x TCR map, CDR3a/CDR3b regions annotated
  <stem>_cdr3_peptide.png         CDR3 x peptide SUBMATRIX  <- the specificity block
  <stem>_interface_metrics.tsv    one-row summary (append across structures)
  <stem>_colour_by_hydrophobicity.pml   PyMOL session script

Why the CDR3 x peptide submatrix matters
----------------------------------------
Most of a TCR-pMHC interface is TCR-vs-MHC framework contact, which is
conserved across essentially all complexes and carries no specificity
information. The discriminating contacts are CDR3(alpha/beta) against the
PEPTIDE. Comparing that submatrix between a positive and its matched negative
(same TCR, different peptide) is the controlled contrast.

Metrics reported (all sign-unambiguous, unlike a KD product)
------------------------------------------------------------
  * contact counts, total and CDR3-vs-peptide
  * buried SASA (Shrake-Rupley), total interface and CDR3-vs-peptide
  * putative H-bonds  (N/O .. N/O <= 3.5 A across the interface)
  * salt bridges      (D/E carboxylate .. K/R/H amine <= 4.0 A)
  * true hydrophobic contacts (BOTH residues KD > 0 -- not a KD product, which
    is also positive for polar-polar pairs and therefore ambiguous)
  * shape/packing proxy: contacts per interface residue

Palette: Okabe-Ito colour-blind-safe (blue -> white -> vermillion diverging).

Run:
  python interface_hydrophobicity.py complex.pdb \
      --mhc-chains A --peptide-chains C --tcr-chains D E \
      --cdr3a CAGEDSGAGSYQLTF --cdr3b CASSPPSTDTQYF \
      --label TCR1_pos --append-metrics all_metrics.tsv
Inspect chains first with --list-chains.
"""
from __future__ import annotations
import argparse, os, sys, copy
import numpy as np

KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,
      'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,
      'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
THREE2ONE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
             'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
             'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

# ---- Okabe-Ito colour-blind-safe palette -----------------------------------
OI = {"blue": "#0072B2", "vermillion": "#D55E00", "green": "#009E73",
      "orange": "#E69F00", "skyblue": "#56B4E9", "purple": "#CC79A7",
      "yellow": "#F0E442", "black": "#000000"}
CDR3A_COL, CDR3B_COL = OI["green"], OI["purple"]

ACID_O = {"OD1","OD2","OE1","OE2"}
BASE_N = {"NZ","NH1","NH2","NE","ND1","NE2"}


def diverging_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    # blue (negative) -> white -> vermillion (positive); both OI-safe
    return LinearSegmentedColormap.from_list(
        "oi_div", [OI["blue"], "#FFFFFF", OI["vermillion"]])


def load_structure(path):
    from Bio.PDB import PDBParser, MMCIFParser
    p = MMCIFParser(QUIET=True) if path.lower().endswith(".cif") else PDBParser(QUIET=True)
    return p.get_structure("cx", path)[0]


def chain_residues(chain):
    """[(resnum, ins, aa1, residue_object)] for standard residues."""
    out = []
    for res in chain:
        if res.id[0] != " ":
            continue
        aa = THREE2ONE.get(res.resname.strip().upper())
        if aa is None:
            continue
        out.append((res.id[1], res.id[2].strip(), aa, res))
    return out


def heavy_coords(res):
    return np.array([a.coord for a in res if a.element != "H"])


def find_cdr3(model, tcr_chains, cdr3_seq):
    """Locate a CDR3 sequence inside the TCR chains.
    Returns (chain_id, set_of_resnums) or (None, set())."""
    if not cdr3_seq:
        return None, set()
    q = cdr3_seq.strip().upper()
    for cid in tcr_chains:
        residues = chain_residues(model[cid])
        seq = "".join(r[2] for r in residues)
        i = seq.find(q)
        if i == -1 and len(q) > 2:                  # tolerate trimmed junction
            i = seq.find(q[1:-1])
            if i != -1:
                i -= 1
        if i != -1:
            span = residues[max(i, 0): i + len(q)]
            return cid, {r[0] for r in span}
    return None, set()


def sasa_of(model, chain_ids):
    """Total SASA (A^2) of the sub-structure containing only chain_ids."""
    from Bio.PDB.SASA import ShrakeRupley
    sub = copy.deepcopy(model)
    for c in [c.id for c in sub]:
        if c not in chain_ids:
            sub.detach_child(c)
    # entity is a Model, so level must be M/C/R/A (not S); use atom level and sum
    ShrakeRupley().compute(sub, level="A")
    return float(sum(a.sasa for a in sub.get_atoms()))


def buried_sasa(model, side_a, side_b):
    """BSA = SASA(A) + SASA(B) - SASA(A+B), total buried across the interface."""
    try:
        return sasa_of(model, side_a) + sasa_of(model, side_b) - sasa_of(model, side_a + side_b)
    except Exception as e:
        print(f"  [warn] SASA failed ({e}); reporting NaN", file=sys.stderr)
        return float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdb")
    ap.add_argument("--mhc-chains", nargs="+", default=["A"])
    ap.add_argument("--peptide-chains", nargs="+", default=["C"])
    ap.add_argument("--tcr-chains", nargs="+", default=["D", "E"])
    ap.add_argument("--cdr3a", default=None, help="CDR3-alpha sequence, e.g. CAGEDSGAGSYQLTF")
    ap.add_argument("--cdr3b", default=None, help="CDR3-beta sequence, e.g. CASSPPSTDTQYF")
    ap.add_argument("--cutoff", type=float, default=5.0)
    ap.add_argument("--hbond-cutoff", type=float, default=3.5)
    ap.add_argument("--saltbridge-cutoff", type=float, default=4.0)
    ap.add_argument("--label", default=None, help="row label for the metrics table")
    ap.add_argument("--append-metrics", default=None,
                    help="append the one-row summary to this TSV (creates with header)")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--list-chains", action="store_true")
    args = ap.parse_args()

    model = load_structure(args.pdb)
    if args.list_chains:
        for c in model:
            res = chain_residues(c)
            seq = "".join(r[2] for r in res)
            print(f"chain {c.id}: {len(res)} residues   {seq[:45]}{'...' if len(seq)>45 else ''}")
        return
    os.makedirs(args.outdir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(args.pdb))[0]
    label = args.label or stem

    present = [c.id for c in model]
    for cid in args.mhc_chains + args.peptide_chains + args.tcr_chains:
        if cid not in present:
            sys.exit(f"chain '{cid}' not in structure; present: {present}")

    # --- locate CDR3 loops -------------------------------------------------
    a_chain, a_res = find_cdr3(model, args.tcr_chains, args.cdr3a)
    b_chain, b_res = find_cdr3(model, args.tcr_chains, args.cdr3b)
    if args.cdr3a and a_chain is None:
        print(f"  [warn] CDR3a '{args.cdr3a}' not found in chains {args.tcr_chains}", file=sys.stderr)
    if args.cdr3b and b_chain is None:
        print(f"  [warn] CDR3b '{args.cdr3b}' not found in chains {args.tcr_chains}", file=sys.stderr)

    def cdr3_of(chain, resnum):
        if chain == a_chain and resnum in a_res: return "CDR3a"
        if chain == b_chain and resnum in b_res: return "CDR3b"
        return ""

    # --- gather residues ---------------------------------------------------
    def collect(chain_ids, side):
        out = []
        for cid in chain_ids:
            for num, ins, aa, res in chain_residues(model[cid]):
                out.append(dict(chain=cid, resnum=num, ins=ins, aa=aa, res=res,
                                coords=heavy_coords(res), kd=KD[aa], side=side,
                                is_pep=(cid in args.peptide_chains),
                                cdr3=cdr3_of(cid, num)))
        return out
    pmhc = collect(args.mhc_chains + args.peptide_chains, "pmhc")
    tcr = collect(args.tcr_chains, "tcr")

    # --- contacts ----------------------------------------------------------
    rows = []
    for r in pmhc:
        for s in tcr:
            if len(r["coords"]) == 0 or len(s["coords"]) == 0:
                continue
            d = np.sqrt(((r["coords"][:, None, :] - s["coords"][None, :, :]) ** 2).sum(-1))
            dmin = float(d.min())
            if dmin > args.cutoff:
                continue
            # putative H-bonds: N/O within hbond cutoff
            hb = 0
            for a1 in r["res"]:
                if a1.element not in ("N", "O"): continue
                for a2 in s["res"]:
                    if a2.element not in ("N", "O"): continue
                    if np.linalg.norm(a1.coord - a2.coord) <= args.hbond_cutoff:
                        hb += 1
            # salt bridges
            sb = 0
            for a1 in r["res"]:
                for a2 in s["res"]:
                    n1, n2 = a1.get_name(), a2.get_name()
                    pair = ((n1 in ACID_O and n2 in BASE_N) or (n1 in BASE_N and n2 in ACID_O))
                    if pair and np.linalg.norm(a1.coord - a2.coord) <= args.saltbridge_cutoff:
                        sb += 1
            rows.append(dict(
                pmhc_chain=r["chain"], pmhc_res=f"{r['aa']}{r['resnum']}{r['ins']}",
                pmhc_resnum=r["resnum"], pmhc_aa=r["aa"], pmhc_kd=r["kd"],
                pmhc_is_peptide=r["is_pep"],
                tcr_chain=s["chain"], tcr_res=f"{s['aa']}{s['resnum']}{s['ins']}",
                tcr_resnum=s["resnum"], tcr_aa=s["aa"], tcr_kd=s["kd"],
                tcr_cdr3=s["cdr3"],
                min_dist=round(dmin, 2),
                hbonds=hb, salt_bridges=sb,
                hydrophobic_pair=bool(r["kd"] > 0 and s["kd"] > 0),
                kd_product=round(r["kd"] * s["kd"], 2)))
    if not rows:
        sys.exit("no inter-chain contacts within cutoff — check chain assignments / cutoff")

    import pandas as pd
    df = pd.DataFrame(rows).sort_values("min_dist")
    df.to_csv(os.path.join(args.outdir, f"{stem}_interface_contacts.tsv"), sep="\t", index=False)

    # --- the specificity block: CDR3 x peptide -----------------------------
    sub = df[(df.pmhc_is_peptide) & (df.tcr_cdr3 != "")]

    # --- metrics -----------------------------------------------------------
    bsa_total = buried_sasa(model, args.mhc_chains + args.peptide_chains, args.tcr_chains)
    bsa_cdr3_pep = float("nan")
    if len(sub):
        # peptide vs the two TCR chains restricted to CDR3 is not a whole-chain
        # split, so report peptide-vs-TCR BSA (the closest well-defined quantity)
        bsa_cdr3_pep = buried_sasa(model, args.peptide_chains, args.tcr_chains)

    m = {
        "label": label, "structure": stem,
        "contacts_total": len(df),
        "contacts_cdr3_peptide": len(sub),
        "pmhc_interface_residues": df.groupby(["pmhc_chain", "pmhc_res"]).ngroups,
        "tcr_interface_residues": df.groupby(["tcr_chain", "tcr_res"]).ngroups,
        "peptide_residues_contacted": df[df.pmhc_is_peptide].groupby(["pmhc_chain", "pmhc_res"]).ngroups,
        "cdr3a_contacts_peptide": int((sub.tcr_cdr3 == "CDR3a").sum()),
        "cdr3b_contacts_peptide": int((sub.tcr_cdr3 == "CDR3b").sum()),
        "hbonds_total": int(df.hbonds.sum()),
        "hbonds_cdr3_peptide": int(sub.hbonds.sum()) if len(sub) else 0,
        "salt_bridges_total": int(df.salt_bridges.sum()),
        "hydrophobic_contacts_total": int(df.hydrophobic_pair.sum()),
        "hydrophobic_contacts_cdr3_peptide": int(sub.hydrophobic_pair.sum()) if len(sub) else 0,
        "buried_sasa_total_A2": round(bsa_total, 1),
        "buried_sasa_peptide_tcr_A2": round(bsa_cdr3_pep, 1),
        "mean_min_dist_cdr3_peptide": round(float(sub.min_dist.mean()), 2) if len(sub) else float("nan"),
        "contacts_per_interface_residue": round(len(df) / max(df.groupby(["tcr_chain","tcr_res"]).ngroups, 1), 2),
    }
    mdf = pd.DataFrame([m])
    mdf.to_csv(os.path.join(args.outdir, f"{stem}_interface_metrics.tsv"), sep="\t", index=False)
    if args.append_metrics:
        hdr = not os.path.exists(args.append_metrics)
        mdf.to_csv(args.append_metrics, sep="\t", index=False, mode="a", header=hdr)

    # --- plots -------------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    cmap = diverging_cmap()

    def draw(frame, path, title, annotate_cdr3):
        # rows: peptide first, then MHC, each by residue number
        rkey = {}
        for _, r in frame.iterrows():
            rkey[(r.pmhc_chain, r.pmhc_res)] = (0 if r.pmhc_is_peptide else 1, r.pmhc_resnum)
        prows = sorted(rkey, key=lambda k: rkey[k])
        # cols: grouped so CDR3a / CDR3b are CONTIGUOUS blocks (else region boxes overlap)
        ckey = {}
        order = {"CDR3a": 0, "CDR3b": 1, "": 2}
        for _, r in frame.iterrows():
            ckey[(r.tcr_chain, r.tcr_res)] = (order.get(r.tcr_cdr3, 2), r.tcr_chain, r.tcr_resnum)
        pcols = sorted(ckey, key=lambda k: ckey[k])
        M = np.full((len(prows), len(pcols)), np.nan)
        ri = {k: i for i, k in enumerate(prows)}; ci = {k: i for i, k in enumerate(pcols)}
        cdr3_of_col = {}
        for _, r in frame.iterrows():
            M[ri[(r.pmhc_chain, r.pmhc_res)], ci[(r.tcr_chain, r.tcr_res)]] = r.kd_product
            cdr3_of_col[(r.tcr_chain, r.tcr_res)] = r.tcr_cdr3
        fig, ax = plt.subplots(figsize=(max(5, .5 * len(pcols) + 3.5),
                                        max(4, .4 * len(prows) + 2.5)))
        im = ax.imshow(M, cmap=cmap, vmin=-20, vmax=20, aspect="auto")
        ax.set_xticks(range(len(pcols)))
        ax.set_xticklabels([f"{c}:{r}" for c, r in pcols], rotation=90, fontsize=7)
        ax.set_yticks(range(len(prows)))
        ax.set_yticklabels([f"{c}:{r}" for c, r in prows], fontsize=7)
        # colour x tick labels by CDR3 region, and draw region bars
        for tick, key in zip(ax.get_xticklabels(), pcols):
            reg = cdr3_of_col.get(key, "")
            if reg == "CDR3a": tick.set_color(CDR3A_COL); tick.set_fontweight("bold")
            elif reg == "CDR3b": tick.set_color(CDR3B_COL); tick.set_fontweight("bold")
        if annotate_cdr3:
            for reg, col in (("CDR3a", CDR3A_COL), ("CDR3b", CDR3B_COL)):
                idx = [i for i, k in enumerate(pcols) if cdr3_of_col.get(k, "") == reg]
                if not idx:
                    continue
                lo, hi = min(idx) - 0.5, max(idx) + 0.5
                ax.add_patch(plt.Rectangle((lo, -0.5), hi - lo, len(prows),
                                           fill=False, edgecolor=col, lw=2.0, zorder=5))
                ax.annotate(reg, xy=((lo + hi) / 2, -0.5), xytext=(0, 4),
                            textcoords="offset points", ha="center", va="bottom",
                            fontsize=9, color=col, fontweight="bold", annotation_clip=False)
        ax.set_xlabel("TCR interface residues"); ax.set_ylabel("pMHC interface residues")
        ax.set_title(title, fontsize=9, pad=18)
        cb = fig.colorbar(im, fraction=0.03, pad=0.02)
        cb.set_label("KD(i)\u00d7KD(j)  (sign-ambiguous; see metrics table)", fontsize=7)
        fig.tight_layout(); fig.savefig(path, dpi=150, bbox_inches="tight"); plt.close(fig)

    draw(df, os.path.join(args.outdir, f"{stem}_interface_full.png"),
         f"{label}: full pMHC\u00d7TCR interface  (CDR3a green / CDR3b purple)", True)
    if len(sub):
        draw(sub, os.path.join(args.outdir, f"{stem}_cdr3_peptide.png"),
             f"{label}: CDR3\u00d7PEPTIDE submatrix  (the specificity block)", True)
    else:
        print("  [warn] no CDR3-peptide contacts — submatrix not drawn "
              "(peptide not engaged by CDR3, or --cdr3a/--cdr3b not matched)", file=sys.stderr)

    # --- PyMOL -------------------------------------------------------------
    pml = [f"load {os.path.abspath(args.pdb)}, {stem}", "hide everything", "show cartoon",
           "bg_color white", "set cartoon_transparency, 0.35", "color grey80"]
    sel_terms = []
    for _, r in df.iterrows():
        for ch, res in ((r.pmhc_chain, r.pmhc_resnum), (r.tcr_chain, r.tcr_resnum)):
            sel_terms.append(f"(chain {ch} and resi {res})")
    for (ch, res), kd in {(r.pmhc_chain, r.pmhc_resnum): r.pmhc_kd for _, r in df.iterrows()}.items():
        pml.append(f"alter (chain {ch} and resi {res}), b={kd}")
    for (ch, res), kd in {(r.tcr_chain, r.tcr_resnum): r.tcr_kd for _, r in df.iterrows()}.items():
        pml.append(f"alter (chain {ch} and resi {res}), b={kd}")
    pml += [f"select interface, ({' or '.join(dict.fromkeys(sel_terms))})",
            "show sticks, interface",
            "spectrum b, blue_white_red, interface, minimum=-4.5, maximum=4.5"]
    if a_chain and a_res:
        pml.append(f"select CDR3a, (chain {a_chain} and resi {'+'.join(map(str,sorted(a_res)))})")
        pml.append(f"color 0x009E73, CDR3a")
    if b_chain and b_res:
        pml.append(f"select CDR3b, (chain {b_chain} and resi {'+'.join(map(str,sorted(b_res)))})")
        pml.append(f"color 0xCC79A7, CDR3b")
    pml += ["rebuild", "orient interface", f"save {stem}_interface.pse"]
    with open(os.path.join(args.outdir, f"{stem}_colour_by_hydrophobicity.pml"), "w") as fh:
        fh.write("\n".join(pml) + "\n")

    # --- console -----------------------------------------------------------
    print(f"[{label}] contacts={m['contacts_total']}  CDR3\u00d7peptide={m['contacts_cdr3_peptide']} "
          f"(a={m['cdr3a_contacts_peptide']}, b={m['cdr3b_contacts_peptide']})")
    print(f"  peptide residues contacted={m['peptide_residues_contacted']}  "
          f"H-bonds(CDR3\u00d7pep)={m['hbonds_cdr3_peptide']}  "
          f"hydrophobic(CDR3\u00d7pep)={m['hydrophobic_contacts_cdr3_peptide']}")
    print(f"  buried SASA total={m['buried_sasa_total_A2']} A^2  peptide-TCR={m['buried_sasa_peptide_tcr_A2']} A^2")
    print(f"  wrote {stem}_interface_contacts.tsv / _interface_metrics.tsv / "
          f"_interface_full.png / _cdr3_peptide.png / _colour_by_hydrophobicity.pml")


if __name__ == "__main__":
    main()
