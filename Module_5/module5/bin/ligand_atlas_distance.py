#!/usr/bin/env python3
"""
Distance from candidate epitopes to the HLA Ligand Atlas (Module 5 safety axis)
===============================================================================

Exact-match absence from the Ligand Atlas is necessary but NOT sufficient: the
Atlas samples a limited allele set (e.g. A*11:01 present, A*33 absent), so
"not observed" often means "not sampled". This script adds the graded version:
how close is each candidate to the nearest *experimentally observed* normal-
tissue ligand.

Why this differs from proteome self-distance
--------------------------------------------
Proteome distance asks "could this resemble any self protein" - a hypothetical
tolerance question. Atlas distance asks "does this resemble something
demonstrably PRESENTED on normal tissue" - a confirmed one. A near-match here
is the more concerning of the two, because T cells have actually been tolerised
against the observed ligand.

Class I vs class II
-------------------
Tracks are scanned and reported SEPARATELY, never pooled:
  * class I  - like-for-like; a same-length match is a direct cross-reactivity
               risk.
  * class II - 13-25mers; a candidate matching an internal window means the
               source region is processed and presented, but in a different
               groove and register. Treat as a cautionary flag, not equivalent
               evidence.
Class is taken from a column if present, else inferred by length
(<= --class1-maxlen  ->  class I), which is flagged in the output.

Metrics (per candidate, per class)
----------------------------------
  nearest_peptide / nearest_allele / nearest_class
  blosum62_norm, atlas_distance = 1 - norm   (higher = further from observed self)
  pct_identity, hamming_distance
  is_exact_match          candidate occurs verbatim in that track
  anchor_only_mismatch    differs from the nearest ligand ONLY at anchor
                          positions (P2 and P-omega) - higher cross-reactivity
                          risk, since TCR-facing residues are identical

Usage
  python ligand_atlas_distance.py --atlas hla_ligand_atlas.tsv \\
      --peptide-file peptides.tsv --out atlas_distance.tsv \\
      --plot fig_atlas_distance.png --fasta-out atlas.fasta
"""
from __future__ import annotations
import argparse, sys
import numpy as np
import pandas as pd

AA = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {a: i for i, a in enumerate(AA)}

# distinct, colour-blind-safe palette (deliberately different from the
# blue/orange used for proteome self-distance)
TEAL   = "#009E73"   # Target panel / circle
PURPLE = "#CC79A7"   # Query panel / diamond
NAVY   = "#0072B2"   # median rule
CMAP   = "BuPu"


def load_blosum():
    from Bio.Align import substitution_matrices
    m = substitution_matrices.load("BLOSUM62")
    M = np.zeros((20, 20), dtype=np.int16)
    for i, a in enumerate(AA):
        for j, b in enumerate(AA):
            M[i, j] = int(m[a, b])
    return M


def pick(df, *cands, contains=None):
    low = {c.lower(): c for c in df.columns}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    if contains:
        for c in df.columns:
            if contains in c.lower():
                return c
    return None


def encode_set(peps):
    """Concatenate peptides with sentinels so no window straddles two ligands."""
    chunks, ids, starts = [], [], []
    total = 0
    for p in peps:
        s = np.frombuffer(str(p).upper().encode(), dtype=np.uint8)
        codes = np.full(len(s), 255, dtype=np.uint8)
        for a, i in AA_IDX.items():
            codes[s == ord(a)] = i
        chunks.append(codes); chunks.append(np.array([255], dtype=np.uint8))
        ids.append(str(p).upper()); starts.append(total)
        total += len(codes) + 1
    if not chunks:
        return None, None, None
    return np.concatenate(chunks), np.array(ids), np.array(starts)


def scan(pep, arr, ids, starts, B, chunk=4_000_000):
    L = len(pep)
    pc = np.array([AA_IDX.get(c, -1) for c in pep], dtype=np.int16)
    if (pc < 0).any() or arr is None or arr.size < L:
        return None
    self_score = int(sum(B[c, c] for c in pc))
    best, bpos = -10**9, -1
    n = arr.size - L + 1
    for lo in range(0, n, chunk):
        hi = min(lo + chunk, n)
        view = np.lib.stride_tricks.sliding_window_view(arr[lo:hi + L - 1], L)
        valid = ~(view == 255).any(axis=1)
        if not valid.any():
            continue
        sc = np.zeros(view.shape[0], dtype=np.int32)
        for k in range(L):
            col = view[:, k].astype(np.int16)
            np.add(sc, B[pc[k]][np.clip(col, 0, 19)], out=sc, where=(col != 255))
        sc[~valid] = -10**9
        j = int(np.argmax(sc))
        if sc[j] > best:
            best, bpos = int(sc[j]), lo + j
    if bpos < 0:
        return None
    win = "".join(AA[c] for c in arr[bpos:bpos + L])
    src = str(ids[int(np.searchsorted(starts, bpos, side="right") - 1)])
    ident = sum(1 for a, b in zip(pep, win) if a == b)
    norm = best / self_score if self_score else np.nan
    # anchors: P2 and the C-terminal residue (class I convention)
    anchors = {1, L - 1}
    mismatches = {i for i, (a, b) in enumerate(zip(pep, win)) if a != b}
    anchor_only = bool(mismatches) and mismatches <= anchors
    return dict(nearest_peptide=win, nearest_source_ligand=src,
                blosum62_norm=round(float(norm), 4),
                atlas_distance=round(float(1 - norm), 4),
                pct_identity=round(100.0 * ident / L, 1),
                hamming_distance=L - ident,
                is_exact_match=bool(ident == L),
                anchor_only_mismatch=anchor_only)


def dumbbell(df, out, title, dist_col="atlas_distance",
             tgt_col="peptide", qry_col="nearest_peptide", label_col=None):
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    from matplotlib.lines import Line2D
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    d = df.dropna(subset=[dist_col]).sort_values(dist_col, ascending=False).reset_index(drop=True)
    n = len(d)
    if n == 0:
        print("  [plot] nothing to draw", file=sys.stderr); return
    med = float(d[dist_col].median()); dmax = float(d[dist_col].max())
    vmin, vmax = float(d[dist_col].min()), dmax
    norm = Normalize(vmin=vmin, vmax=vmax); cmap = plt.get_cmap(CMAP)

    CHAR_W, PAD = 0.0145, 0.022
    box_wL = CHAR_W * int(d[tgt_col].astype(str).str.len().max()) + 2 * PAD
    box_wR = CHAR_W * int(d[qry_col].astype(str).str.len().max()) + 2 * PAD
    x0b, x1b = 0.0, 1.0
    tlo, thi = box_wL + 0.045, x1b - box_wR - 0.045
    span = dmax * 1.10 if dmax > 0 else 1.0
    to_t = lambda v: tlo + (v / span) * (thi - tlo)

    fig, ax = plt.subplots(figsize=(11.0, max(3.2, 0.42 * n + 2.0)))
    ax.add_patch(FancyBboxPatch((x0b, -0.5), box_wL, float(n),
                                boxstyle="round,pad=0.008,rounding_size=0.018",
                                facecolor=TEAL, edgecolor="none", zorder=1))
    ax.add_patch(FancyBboxPatch((x1b - box_wR, -0.5), box_wR, float(n),
                                boxstyle="round,pad=0.008,rounding_size=0.018",
                                facecolor=PURPLE, edgecolor="none", zorder=1))
    for i, r in d.iterrows():
        y = n - 1 - i; v = float(r[dist_col])
        xa, xb = to_t(0.0), to_t(v)
        ax.text(x0b + box_wL / 2, y, str(r[tgt_col]), ha="center", va="center",
                fontsize=9, color="white", family="monospace", zorder=3)
        ax.text(x1b - box_wR / 2, y, str(r[qry_col]), ha="center", va="center",
                fontsize=9, color="white", family="monospace", zorder=3)
        if label_col and label_col in d.columns and pd.notna(r[label_col]):
            ax.text(x0b - 0.012, y, str(r[label_col]), ha="right", va="center",
                    fontsize=7.5, color="#444444", zorder=3)
        ax.plot([x0b + box_wL, x1b - box_wR], [y, y], ls=(0, (4, 3)),
                color="black", lw=1.0, zorder=2)
        ax.plot([x0b + box_wL], [y], marker="|", ms=9, color="black", zorder=3)
        ax.plot([x1b - box_wR], [y], marker="|", ms=9, color="black", zorder=3)
        ax.plot([xa, xb], [y, y], "-", color=cmap(norm(v)), lw=3.0,
                solid_capstyle="round", zorder=4, alpha=0.95)
        ax.scatter([xa], [y], marker="o", s=115, color=cmap(norm(v)),
                   edgecolor=TEAL, linewidth=1.5, zorder=6)
        ax.scatter([xb], [y], marker="D", s=95, color=cmap(norm(v)),
                   edgecolor=PURPLE, linewidth=1.5, zorder=6)
        if bool(r.get("anchor_only_mismatch", False)) or bool(r.get("is_exact_match", False)):
            ax.text(xb + 0.012, y, "\u26a0", ha="left", va="center",
                    fontsize=11, color="#B22222", zorder=7)

    ax.axvline(to_t(med), color=NAVY, ls="--", lw=1.8, zorder=5)
    ax.text(to_t(med), n - 0.30, f"median\n{med:.3f}", ha="center", va="bottom",
            fontsize=8.5, color=NAVY, fontweight="bold")
    step = 0.1 if span <= 0.6 else 0.2
    ticks = np.arange(0.0, span + 1e-9, step)
    ax.set_xticks([to_t(t) for t in ticks])
    ax.set_xticklabels([f"{t:.1f}" for t in ticks], fontsize=8)
    ax.set_xlabel("distance to nearest observed ligand  "
                  "(gap between \u25cf Target and \u25c6 Query)", fontsize=9.5)
    ax.set_xlim(x0b - 0.10, x1b + 0.01); ax.set_ylim(-1.5, n + 0.6); ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.text(x0b + box_wL / 2, -0.72, "Target", ha="center", va="top",
            fontsize=9.5, color=TEAL, fontweight="bold")
    ax.text(x1b - box_wR / 2, -0.72, "Query (Ligand Atlas)", ha="center", va="top",
            fontsize=9.5, color=PURPLE, fontweight="bold")
    ax.set_title(title, fontsize=12, fontweight="bold", pad=14)
    sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.02,
                      ticks=np.round(np.linspace(vmin, vmax, 6), 3))
    cb.set_label("distance to nearest observed ligand", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc="white", mec=TEAL,
                              mew=1.5, ms=9, label="Target (candidate peptide)"),
                       Line2D([], [], marker="D", ls="none", mfc="white", mec=PURPLE,
                              mew=1.5, ms=8, label="Query (nearest atlas ligand)"),
                       Line2D([], [], color=NAVY, ls="--", lw=1.8, label="median distance"),
                       Line2D([], [], marker="$\u26a0$", ls="none", color="#B22222",
                              ms=10, label="exact / anchor-only mismatch")],
              frameon=False, fontsize=8.5, loc="upper center",
              bbox_to_anchor=(0.5, -0.16 - 0.10 / max(n, 1)), ncol=2,
              columnspacing=2.2, handletextpad=0.8)
    fig.tight_layout(rect=[0, 0.02, 1, 1])
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"  wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", required=True, help="Ligand Atlas TSV")
    ap.add_argument("--peptides", nargs="*", default=None)
    ap.add_argument("--peptide-file", default=None)
    ap.add_argument("--seq-col", default=None)
    ap.add_argument("--class-col", default=None)
    ap.add_argument("--class1-maxlen", type=int, default=14,
                    help="if no class column, ligands <= this length are class I")
    ap.add_argument("--fasta-out", default=None,
                    help="also write the atlas peptides out as FASTA")
    ap.add_argument("--out", default="atlas_distance.tsv")
    ap.add_argument("--plot", default=None)
    ap.add_argument("--label-col", default="label")
    args = ap.parse_args()

    at = pd.read_csv(args.atlas, sep=None, engine="python")
    scol = args.seq_col or pick(at, "peptide_sequence", "peptide", "sequence",
                                contains="sequence")
    if scol is None:
        sys.exit(f"could not find a peptide column in the atlas; got {list(at.columns)}")
    ccol = args.class_col or pick(at, "hla_class", "class", contains="class")
    at[scol] = at[scol].astype(str).str.strip().str.upper()
    at = at[at[scol].str.fullmatch(f"[{AA}]+")].drop_duplicates(scol)
    at["_len"] = at[scol].str.len()
    if ccol:
        cls = at[ccol].astype(str).str.upper()
        at["_class"] = np.where(cls.str.contains("II"), "II",
                                np.where(cls.str.contains("I"), "I", "unknown"))
        src = f"column '{ccol}'"
    else:
        at["_class"] = np.where(at["_len"] <= args.class1_maxlen, "I", "II")
        src = f"inferred by length (<= {args.class1_maxlen} = class I)"
    print(f"[atlas] {len(at):,} unique peptides | class from {src}")
    print(at.groupby("_class")["_len"].agg(["size", "min", "median", "max"]).to_string())

    if args.fasta_out:
        with open(args.fasta_out, "w") as fh:
            for i, (p, c) in enumerate(zip(at[scol], at["_class"]), start=1):
                fh.write(f">atlas{i}|class{c}|len{len(p)}\n{p}\n")
        print(f"[atlas] wrote FASTA -> {args.fasta_out}")

    meta, peps = None, list(args.peptides or [])
    if args.peptide_file:
        t = pd.read_csv(args.peptide_file, sep=None, engine="python")
        pc = pick(t, "peptide", contains="peptide")
        if pc is None:
            peps += [l.strip() for l in open(args.peptide_file) if l.strip()]
        else:
            meta = t.rename(columns={pc: "peptide"})
            meta["peptide"] = meta["peptide"].astype(str).str.strip().str.upper()
            peps += meta["peptide"].tolist()
    peps = [p.strip().upper() for p in dict.fromkeys(peps) if p.strip()]
    if not peps:
        sys.exit("no candidate peptides given")

    B = load_blosum()
    tracks = {}
    for cl in ("I", "II"):
        sub = at.loc[at["_class"] == cl, scol].tolist()
        tracks[cl] = encode_set(sub) if sub else (None, None, None)
        print(f"[track class {cl}] {len(sub):,} ligands")

    rows = []
    for p in peps:
        rec = dict(peptide=p, length=len(p))
        for cl in ("I", "II"):
            arr, ids, starts = tracks[cl]
            r = scan(p, arr, ids, starts, B) if arr is not None else None
            if r:
                rec.update({f"{k}_class{cl}": v for k, v in r.items()})
        rows.append(rec)
        d1 = rec.get("atlas_distance_classI"); d2 = rec.get("atlas_distance_classII")
        print(f"  {p:14s} classI d={d1}  classII d={d2}")

    df = pd.DataFrame(rows)
    if meta is not None:
        extra = [c for c in meta.columns if c != "peptide"]
        if extra:
            df = df.merge(meta[["peptide"] + extra].drop_duplicates("peptide"),
                          on="peptide", how="left")
    df.to_csv(args.out, sep="\t", index=False)
    print(f"\nwrote {args.out}")

    for flag, msg in (("is_exact_match_classI", "EXACT class-I ligand match"),
                      ("is_exact_match_classII", "EXACT class-II ligand match"),
                      ("anchor_only_mismatch_classI", "anchor-only mismatch vs class-I ligand")):
        if flag in df.columns and df[flag].fillna(False).any():
            print(f"[!] {msg}: {df.loc[df[flag].fillna(False), 'peptide'].tolist()}")

    if args.plot:
        for cl, tag in (("I", "class I"), ("II", "class II")):
            dc = f"atlas_distance_class{cl}"
            if dc not in df.columns:
                continue
            sub = df.rename(columns={dc: "atlas_distance",
                                     f"nearest_peptide_class{cl}": "nearest_peptide",
                                     f"is_exact_match_class{cl}": "is_exact_match",
                                     f"anchor_only_mismatch_class{cl}": "anchor_only_mismatch"})
            out = args.plot.replace(".png", f"_class{cl}.png")
            dumbbell(sub, out, f"Distance to nearest observed ligand \u2014 HLA {tag}",
                     label_col=args.label_col if args.label_col in sub.columns else None)


if __name__ == "__main__":
    main()
