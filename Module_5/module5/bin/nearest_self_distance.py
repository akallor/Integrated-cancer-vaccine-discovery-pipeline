#!/usr/bin/env python3
"""
Nearest-self distance for candidate epitopes  (Module 5, self-tolerance axis)
=============================================================================

For every candidate peptide, find the most similar SAME-LENGTH window anywhere
in the human proteome and report how far the candidate sits from it. This is
the "how non-self is this peptide" axis, computed without the short-alignment
pathologies that make BLAST-based foreignness scores unstable on 9-11mers.

Why an exhaustive scan rather than BLAST
----------------------------------------
BLAST is a heuristic built for long sequences; on 9-11mers it needs contrived
parameters (`-task blastp-short -word_size 2 -evalue 200000`) and can still
miss the true best window, and its local alignments happily report a 5-residue
hit as a "match" — which is exactly the artefact that inflates foreignness
scores. Here every same-length window in the proteome is scored exactly, so
the answer is the true optimum by construction. Vectorised with numpy, a
~20M-residue proteome takes a few seconds per peptide.

Metrics per peptide
-------------------
  nearest_self_peptide   the best-matching human window
  nearest_self_protein   its source protein id
  blosum62_raw           BLOSUM62 sum over aligned positions
  blosum62_norm          raw / self-score  (1.0 = identical to self)
  self_distance          1 - blosum62_norm  -> THE SCORE (higher = less self)
  pct_identity           exact matches / length
  hamming_distance       substitutions to the nearest self window
  is_exact_self_match    peptide occurs verbatim in the proteome (hard flag)

An exact self match is a hard exclusion for a vaccine candidate, not merely a
low score, so it is reported as its own boolean.

Usage
-----
  python nearest_self_distance.py --peptides MTFPATWTGAK LQIPWKLLK KILEGITLILK \
      --proteome UP000005640_9606.fasta --out self_distance.tsv

  python nearest_self_distance.py --peptide-file peptides.tsv \
      --proteome human.fasta --out self_distance.tsv --plot self_distance.png

--peptide-file may be a plain list (one per line) or a table with a 'peptide'
column plus any metadata (e.g. label) you want carried through to the output.
"""
from __future__ import annotations
import argparse, os, sys, gzip
import numpy as np
import pandas as pd

AA = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {a: i for i, a in enumerate(AA)}
OI = {"blue": "#0072B2", "orange": "#E69F00", "vermillion": "#D55E00",
      "green": "#009E73", "grey": "#999999"}


def load_blosum():
    from Bio.Align import substitution_matrices
    m = substitution_matrices.load("BLOSUM62")
    M = np.zeros((20, 20), dtype=np.int16)
    for i, a in enumerate(AA):
        for j, b in enumerate(AA):
            M[i, j] = int(m[a, b])
    return M


def read_fasta(path):
    """Yield (id, seq). Handles .gz."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        pid, buf = None, []
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(buf)
                head = line[1:]
                # UniProt style sp|P12345|NAME_HUMAN -> P12345
                parts = head.split("|")
                pid = parts[1] if len(parts) >= 3 else head.split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if pid is not None:
            yield pid, "".join(buf)


def encode_proteome(path, verbose=True):
    """Concatenate proteome into one uint8 array with sentinels between proteins
    so no window can straddle two proteins."""
    seqs, ids, starts = [], [], []
    total = 0
    for pid, seq in read_fasta(path):
        s = np.frombuffer(seq.encode(), dtype=np.uint8)
        codes = np.full(len(s), 255, dtype=np.uint8)
        for a, i in AA_IDX.items():
            codes[s == ord(a)] = i
        seqs.append(codes)
        seqs.append(np.array([255], dtype=np.uint8))   # sentinel
        ids.append(pid); starts.append(total)
        total += len(codes) + 1
    if not seqs:
        sys.exit(f"[proteome] no sequences parsed from {path}")
    arr = np.concatenate(seqs)
    if verbose:
        print(f"[proteome] {len(ids)} proteins, {arr.size:,} positions", file=sys.stderr)
    return arr, np.array(ids), np.array(starts)


def scan(pep, arr, ids, starts, B, chunk=4_000_000):
    """Exact best same-length window. Returns dict of metrics."""
    L = len(pep)
    pcodes = np.array([AA_IDX.get(c, -1) for c in pep], dtype=np.int16)
    if (pcodes < 0).any():
        return None
    self_score = int(sum(B[c, c] for c in pcodes))

    best_score, best_pos = -10**9, -1
    n = arr.size - L + 1
    for lo in range(0, n, chunk):
        hi = min(lo + chunk, n)
        # windows view: (hi-lo, L) without copying
        view = np.lib.stride_tricks.sliding_window_view(arr[lo:hi + L - 1], L)
        valid = ~(view == 255).any(axis=1)
        if not valid.any():
            continue
        sc = np.zeros(view.shape[0], dtype=np.int32)
        for k in range(L):
            col = view[:, k].astype(np.int16)
            np.add(sc, B[pcodes[k]][np.clip(col, 0, 19)], out=sc,
                   where=(col != 255))
        sc[~valid] = -10**9
        j = int(np.argmax(sc))
        if sc[j] > best_score:
            best_score, best_pos = int(sc[j]), lo + j

    if best_pos < 0:
        return None
    win = arr[best_pos:best_pos + L]
    win_seq = "".join(AA[c] for c in win)
    pi = int(np.searchsorted(starts, best_pos, side="right") - 1)
    ident = sum(1 for a, b in zip(pep, win_seq) if a == b)
    norm = best_score / self_score if self_score else np.nan
    return dict(nearest_self_peptide=win_seq,
                nearest_self_protein=str(ids[pi]),
                blosum62_raw=best_score,
                blosum62_self=self_score,
                blosum62_norm=round(float(norm), 4),
                self_distance=round(float(1.0 - norm), 4),
                pct_identity=round(100.0 * ident / L, 1),
                hamming_distance=L - ident,
                is_exact_self_match=bool(ident == L))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--peptides", nargs="*", default=None)
    ap.add_argument("--peptide-file", default=None,
                    help="one peptide per line, or a table with a 'peptide' column")
    ap.add_argument("--proteome", required=True,
                    help="human proteome FASTA (UniProt reference, .fasta or .gz)")
    ap.add_argument("--out", default="self_distance.tsv")
    ap.add_argument("--plot", default=None, help="optional PNG of self_distance by label")
    ap.add_argument("--chunk", type=int, default=4_000_000)
    args = ap.parse_args()

    meta = None
    peps = list(args.peptides or [])
    if args.peptide_file:
        try:
            t = pd.read_csv(args.peptide_file, sep=None, engine="python")
            col = next((c for c in t.columns if c.strip().lower() == "peptide"), None)
            if col:
                meta = t.rename(columns={col: "peptide"})
                peps += meta["peptide"].astype(str).tolist()
            else:
                raise ValueError
        except Exception:
            peps += [l.strip() for l in open(args.peptide_file) if l.strip()]
    peps = [p.strip().upper() for p in dict.fromkeys(peps) if p.strip()]
    if not peps:
        sys.exit("no peptides given")

    B = load_blosum()
    arr, ids, starts = encode_proteome(args.proteome)

    rows = []
    for p in peps:
        r = scan(p, arr, ids, starts, B, chunk=args.chunk)
        if r is None:
            print(f"  [skip] {p}: non-standard residue", file=sys.stderr)
            rows.append(dict(peptide=p, length=len(p)))
            continue
        rows.append(dict(peptide=p, length=len(p), **r))
        print(f"  {p:14s} d_self={r['self_distance']:.3f}  "
              f"id={r['pct_identity']:5.1f}%  ham={r['hamming_distance']}  "
              f"nearest={r['nearest_self_peptide']} ({r['nearest_self_protein']})"
              + ("   *** EXACT SELF MATCH ***" if r["is_exact_self_match"] else ""))

    df = pd.DataFrame(rows)
    if meta is not None:
        extra = [c for c in meta.columns if c != "peptide"]
        if extra:
            meta["peptide"] = meta["peptide"].astype(str).str.strip().str.upper()
            df = df.merge(meta[["peptide"] + extra].drop_duplicates("peptide"),
                          on="peptide", how="left")
    df = df.sort_values("self_distance", ascending=False)
    df.to_csv(args.out, sep="\t", index=False)
    print(f"\nwrote {args.out}")

    if df.get("is_exact_self_match", pd.Series(dtype=bool)).any():
        bad = df[df.is_exact_self_match].peptide.tolist()
        print(f"\n[!] EXACT self matches (hard-exclude as vaccine candidates): {bad}")

    if args.plot and "label" in df.columns:
        import matplotlib
        matplotlib.use("Agg"); import matplotlib.pyplot as plt
        labs = list(dict.fromkeys(df["label"].astype(str)))
        cols = {l: (OI["blue"] if "pos" in l.lower() else OI["orange"]) for l in labs}
        fig, ax = plt.subplots(figsize=(max(5, 0.55 * len(df) + 2), 4.0))
        d = df.sort_values("self_distance")
        ax.barh(range(len(d)), d["self_distance"],
                color=[cols[str(l)] for l in d["label"]], edgecolor="black", lw=0.5)
        ax.set_yticks(range(len(d))); ax.set_yticklabels(d["peptide"], fontsize=8)
        ax.set_xlabel("self distance  (1 \u2212 BLOSUM62 normalised; higher = less self)")
        ax.set_title("Distance to nearest human self peptide", fontsize=11, fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(facecolor=OI["blue"], edgecolor="black", label="positive"),
                           Patch(facecolor=OI["orange"], edgecolor="black", label="negative")],
                  frameon=False, fontsize=9)
        fig.tight_layout(); fig.savefig(args.plot, dpi=150, bbox_inches="tight")
        print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()
