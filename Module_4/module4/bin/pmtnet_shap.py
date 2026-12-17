#!/usr/bin/env python3
"""
pMTnet explainability — per-position attribution over CDR3beta x peptide
========================================================================

pMTnet is a sequence model (LSTM + autoencoder over CDR3beta and peptide), so
the unit of explanation is the *sequence position*: which CDR3 loop residues and
which peptide positions drive the rank. We perturb one position at a time by
ablating it to alanine and see how pMTnet's reactivity moves.

Two methods (both call pMTnet the SAME way — see the hook below):
  --method alascan     single-position alanine scan: ablate each position once,
                       attribution = drop in reactivity vs wild-type. ~ (len CDR3
                       + len peptide + 1) pMTnet queries per pair. FAST — start here.
  --method kernelshap  KernelSHAP over position coalitions (additive Shapley
                       values). --nsamples coalitions per pair. SLOW on pMTnet.

Reactivity orientation: pMTnet Rank is "lower = more reactive", so we explain the
signal s = -Rank. Positive attribution => that residue makes the pair look MORE
reactive.

The ONE thing that touches your install is the pMTnet command template
(--pmtnet-cmd). Everything perturbs, batches (one pMTnet run per pair, de-duped),
parses and plots here. --mode demo uses a transparent stand-in so you can verify
the plumbing with no pMTnet.
"""
from __future__ import annotations
import argparse, os, sys, shlex, shutil, subprocess, tempfile
import numpy as np
import pandas as pd

AAS = "ACDEFGHIKLMNPQRSTVWY"
BACKGROUND = "A"          # ablation residue (alanine scan)

# Okabe-Ito colour-blind-safe palette
OI = {"black": "#000000", "orange": "#E69F00", "skyblue": "#56B4E9",
      "green": "#009E73", "yellow": "#F0E442", "blue": "#0072B2",
      "vermillion": "#D55E00", "purple": "#CC79A7"}
POS_COL, NEG_COL = OI["vermillion"], OI["blue"]         # + = more reactive, - = less
OI_CATEGORICAL = [OI["blue"], OI["vermillion"], OI["green"], OI["orange"],
                  OI["purple"], OI["skyblue"], OI["yellow"], OI["black"]]

# default pMTnet CLI (Lu et al. 2021 layout). {input} and {outdir} are filled in.
# EDIT the paths (pMTnet.py, -library) to your install, or pass --pmtnet-cmd.
DEFAULT_PMTNET_CMD = ("python pMTnet.py -input {input} -library ./library "
                      "-output {outdir} -output_log {outdir}/pmtnet.log")


# --------------------------------------------------------------------------- #
# 1.  The pMTnet hook  — predict(triples) -> reactivity signal (higher=reactive)
#     triples: list of (cdr3b, peptide, hla). ONE pMTnet run per call, de-duped.
# --------------------------------------------------------------------------- #
def make_predict(mode: str, cmd_tmpl: str, out_rel: str, rank_col: str,
                 keep_temp: bool):
    if mode == "demo":
        KD = dict(zip(AAS, [1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8,
                            1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3]))
        def f(triples):
            out = []
            for cdr3b, pep, _hla in triples:
                core = cdr3b[3:-1] if len(cdr3b) > 4 else cdr3b
                s = 0.15 * np.mean([KD.get(a, 0) for a in core]) if core else 0.0
                s += 0.30 * KD.get(pep[-1], 0) if pep else 0.0
                out.append(s)
            return np.array(out, float)
        return f

    if mode == "pmtnet":
        def f(triples):
            triples = [(str(c), str(p), str(h)) for c, p, h in triples]
            uniq = list(dict.fromkeys(triples))            # unique, order-preserving
            tmpd = tempfile.mkdtemp(prefix="pmtnet_shap_")
            try:
                inp = os.path.join(tmpd, "input.csv")
                with open(inp, "w") as fh:
                    fh.write("CDR3,Antigen,HLA\n")
                    for c, p, h in uniq:
                        fh.write(f"{c},{p},{h}\n")
                cmd = cmd_tmpl.format(input=shlex.quote(inp), outdir=shlex.quote(tmpd))
                subprocess.run(shlex.split(cmd), check=True)
                outp = os.path.join(tmpd, out_rel)
                if not os.path.exists(outp):
                    sys.exit(f"[pmtnet] expected output {outp} not found — check "
                             f"--pmtnet-out and that the command writes there.")
                res = pd.read_csv(outp, sep=None, engine="python")
                res.columns = [x.strip() for x in res.columns]
                for need in ("CDR3", "Antigen", "HLA", rank_col):
                    if need not in res.columns:
                        sys.exit(f"[pmtnet] output missing column {need!r}; got {list(res.columns)}")
                lut = {(str(a), str(b), str(c)): float(r)
                       for a, b, c, r in zip(res["CDR3"], res["Antigen"], res["HLA"], res[rank_col])}
            finally:
                if not keep_temp:
                    shutil.rmtree(tmpd, ignore_errors=True)
            ranks = np.array([lut.get(t, np.nan) for t in triples], float)
            miss = int(np.isnan(ranks).sum())
            if miss:
                print(f"[pmtnet] warning: {miss}/{len(triples)} perturbed rows missing "
                      f"from pMTnet output (kept NaN, dropped from the fit)", file=sys.stderr)
            return -ranks                                   # reactivity = -Rank
        return f

    sys.exit(f"unknown mode {mode!r}")


# --------------------------------------------------------------------------- #
# 2a.  Alanine scan (cheap, recommended first pass)                           #
# --------------------------------------------------------------------------- #
def alanine_scan(cdr3b, peptide, hla, predict):
    L1, L2 = len(cdr3b), len(peptide)
    labels = ([("CDR3b", i, cdr3b[i]) for i in range(L1)] +
              [("peptide", j, peptide[j]) for j in range(L2)])
    triples = [(cdr3b, peptide, hla)]                       # wild-type first
    for i in range(L1):
        c = cdr3b[:i] + BACKGROUND + cdr3b[i + 1:]
        triples.append((c, peptide, hla))
    for j in range(L2):
        p = peptide[:j] + BACKGROUND + peptide[j + 1:]
        triples.append((cdr3b, p, hla))
    fx = predict(triples)
    wt = fx[0]
    attribution = wt - fx[1:]        # reactivity lost when the residue is ablated
    df = pd.DataFrame(labels, columns=["region", "position", "residue"])
    df["attribution"] = attribution
    df.attrs["wt_signal"] = float(wt)
    df.attrs["method"] = "alascan"
    return df


# --------------------------------------------------------------------------- #
# 2b.  KernelSHAP over position coalitions (expensive on pMTnet)              #
# --------------------------------------------------------------------------- #
def kernelshap(cdr3b, peptide, hla, predict, nsamples=2000, seed=0):
    rng = np.random.default_rng(seed)
    L1, L2 = len(cdr3b), len(peptide)
    M = L1 + L2
    labels = ([("CDR3b", i, cdr3b[i]) for i in range(L1)] +
              [("peptide", j, peptide[j]) for j in range(L2)])

    def build(mask):
        c = "".join(cdr3b[i] if mask[i] else BACKGROUND for i in range(L1))
        p = "".join(peptide[j] if mask[L1 + j] else BACKGROUND for j in range(L2))
        return (c, p, hla)

    def kernel_w(z):
        if z == 0 or z == M:
            return 1e6
        from math import comb
        return (M - 1) / (comb(M, z) * z * (M - z))

    masks = [np.zeros(M, int), np.ones(M, int)]
    for _ in range(nsamples):
        z = rng.integers(1, M)
        m = np.zeros(M, int)
        m[rng.choice(M, size=z, replace=False)] = 1
        masks.append(m)
    masks = np.array(masks)

    fx = predict([build(m) for m in masks])
    ok = np.isfinite(fx)                                    # drop failed perturbations
    masks, fx = masks[ok], fx[ok]
    w = np.array([kernel_w(int(m.sum())) for m in masks])
    X = np.hstack([np.ones((len(masks), 1)), masks])
    Wd = np.diag(w)
    beta = np.linalg.lstsq(X.T @ Wd @ X + 1e-8 * np.eye(M + 1),
                           X.T @ Wd @ fx, rcond=None)[0]
    df = pd.DataFrame(labels, columns=["region", "position", "residue"])
    df["attribution"] = beta[1:]
    df.attrs["base_value"] = float(beta[0])
    df.attrs["method"] = "kernelshap"
    return df


# --------------------------------------------------------------------------- #
# 3.  Plot                                                                     #
# --------------------------------------------------------------------------- #
def plot_attribution(df, title, path, split=False):
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt

    def _bars(ax, sub, region_title):
        cols = [POS_COL if v >= 0 else NEG_COL for v in sub["attribution"]]
        ax.bar(range(len(sub)), sub["attribution"], color=cols)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels([f"{r.residue}\n{r.region[:4]}{r.position + 1}" for r in sub.itertuples()],
                           fontsize=7)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_title(region_title, fontsize=9)

    if split:
        cdr = df[df.region == "CDR3b"].reset_index(drop=True)
        pep = df[df.region == "peptide"].reset_index(drop=True)
        w = max(6, 0.34 * len(df) + 2)
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(w, 3.6), sharey=False,
                                     gridspec_kw={"width_ratios": [max(len(cdr), 1), max(len(pep), 1)]})
        _bars(a1, cdr, "CDR3\u03b2")
        _bars(a2, pep, "peptide")
        a1.set_ylabel("attribution  (+ = more reactive)")
        fig.suptitle(title, fontsize=9)
        fig.tight_layout(rect=[0, 0, 1, 0.95])
    else:
        fig, ax = plt.subplots(figsize=(max(6, 0.34 * len(df) + 2), 3.4))
        _bars(ax, df, "")
        ax.set_ylabel("attribution  (+ = more reactive)")
        ax.set_title(title, fontsize=9)
        n_cdr3 = int((df["region"] == "CDR3b").sum())
        ax.axvline(n_cdr3 - 0.5, color="grey", ls="--", lw=0.8)
    fig.savefig(path, dpi=150, bbox_inches="tight"); plt.close(fig)


def plot_group_swarm(out: pd.DataFrame, outdir: str):
    """One beeswarm per clonotype (shared CDR3beta) that was tested against >=2
    peptides: per-position attribution, one dot per peptide, so you can see which
    residues pMTnet keys on *consistently* across the peptide panel. CDR3beta
    positions are shared within the group (dots align); peptide positions align
    only where the peptides are the same length. Mean per position marked."""
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    written = []
    for cdr3b, g in out.groupby("cdr3b"):
        combos = g[["peptide", "hla"]].drop_duplicates()
        if len(combos) < 2:
            continue
        # position axis = union of (region, position), ordered CDR3b then peptide.
        # NB key on (region, position) NOT residue: different peptides differ in
        # residue at the same index and must share one x-slot.
        order = (g[["region", "position"]].drop_duplicates()
                 .assign(rk=lambda d: (d.region != "CDR3b").astype(int))
                 .sort_values(["rk", "position"]).reset_index(drop=True))
        pos_key = {(r.region, r.position): i for i, r in enumerate(order.itertuples())}
        L1 = int((order.region == "CDR3b").sum())
        # CDR3b residues are shared within the clonotype -> label with the residue;
        # peptide residues differ across peptides -> label by index only.
        cdr_res = {int(r.position): r.residue for r in
                   g[g.region == "CDR3b"][["position", "residue"]].drop_duplicates().itertuples()}
        xlabels = []
        for r in order.itertuples():
            if r.region == "CDR3b":
                xlabels.append(f"{cdr_res.get(int(r.position), '')}\nCDR3{r.position + 1}")
            else:
                xlabels.append(f"pept{r.position + 1}")
        fig, ax = plt.subplots(figsize=(max(7, 0.36 * len(order) + 2), 4.0))
        peps = list(combos.itertuples(index=False))
        rng = np.random.default_rng(0)
        for k, (pep, hla) in enumerate(peps):
            sub = g[(g.peptide == pep) & (g.hla == hla)]
            xs = [pos_key[(r.region, r.position)] for r in sub.itertuples()]
            xj = np.array(xs) + rng.uniform(-0.22, 0.22, size=len(xs))
            ax.scatter(xj, sub["attribution"], s=26, alpha=0.85,
                       color=OI_CATEGORICAL[k % len(OI_CATEGORICAL)],
                       edgecolor="white", linewidth=0.4, label=f"{pep} ({hla})", zorder=3)
        # per-position mean dash
        m = g.groupby(["region", "position"])["attribution"].mean()
        for (region, position), val in m.items():
            i = pos_key[(region, position)]
            ax.plot([i - 0.3, i + 0.3], [val, val], color="k", lw=1.4, zorder=4)
        ax.axhline(0, color="k", lw=0.6)
        ax.axvline(L1 - 0.5, color="grey", ls="--", lw=0.8)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(xlabels, fontsize=7)
        ax.set_ylabel("attribution  (+ = more reactive)")
        ax.set_title(f"pMTnet alascan \u00b7 {cdr3b} \u00b7 attribution across {len(peps)} "
                     f"peptide(s)  (black dash = per-position mean)", fontsize=9)
        ax.legend(fontsize=7, frameon=False, ncol=min(3, len(peps)), loc="best")
        tag = cdr3b.replace("*", "").replace(":", "")
        path = os.path.join(outdir, f"swarm_{tag}.png")
        fig.tight_layout(); fig.savefig(path, dpi=150, bbox_inches="tight"); plt.close(fig)
        written.append(path)
    return written


# --------------------------------------------------------------------------- #
def _pick(colmap, *names):
    for n in names:
        if n in colmap:
            return colmap[n]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", help="CSV/TSV of pairs to explain; columns "
                                    "CDR3/Antigen/HLA or cdr3b/peptide/hla")
    ap.add_argument("--cdr3b"); ap.add_argument("--peptide")
    ap.add_argument("--hla", default="A*02:01", help="fallback HLA if the pairs file has no HLA column")
    ap.add_argument("--mode", choices=["demo", "pmtnet"], default="demo")
    ap.add_argument("--method", choices=["alascan", "kernelshap"], default="alascan")
    ap.add_argument("--nsamples", type=int, default=2000, help="kernelshap coalitions per pair")
    ap.add_argument("--pmtnet-cmd", default=DEFAULT_PMTNET_CMD,
                    help="command template with {input} and {outdir}; EDIT paths to your install")
    ap.add_argument("--pmtnet-out", default="prediction.csv",
                    help="prediction file pMTnet writes inside {outdir}")
    ap.add_argument("--rank-col", default="Rank")
    ap.add_argument("--split-regions", action="store_true",
                    help="render CDR3beta and peptide as separately-scaled sub-panels "
                         "(so the peptide bars aren't dwarfed by the CDR3 bars)")
    ap.add_argument("--keep-temp", action="store_true", help="keep pMTnet temp dirs for debugging")
    ap.add_argument("--outdir", default="pmtnet_shap_out")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if args.pairs:
        raw = pd.read_csv(args.pairs, sep=None, engine="python")
        cmap = {c.lower(): c for c in raw.columns}
        cdr_c = _pick(cmap, "cdr3b", "cdr3", "cdr3_b", "cdr3beta")
        pep_c = _pick(cmap, "peptide", "antigen", "epitope")
        hla_c = _pick(cmap, "hla", "allele", "mhc")
        if cdr_c is None or pep_c is None:
            sys.exit(f"[pairs] need a CDR3/Antigen (or cdr3b/peptide) column pair; got {list(raw.columns)}")
        pairs = pd.DataFrame({
            "cdr3b": raw[cdr_c].astype(str).str.strip(),
            "peptide": raw[pep_c].astype(str).str.strip().str.upper(),
            "hla": (raw[hla_c].astype(str).str.strip() if hla_c else args.hla),
        }).drop_duplicates().reset_index(drop=True)
    else:
        if not (args.cdr3b and args.peptide):
            sys.exit("give --pairs or both --cdr3b and --peptide")
        pairs = pd.DataFrame([dict(cdr3b=args.cdr3b, peptide=args.peptide.upper(), hla=args.hla)])

    predict = make_predict(args.mode, args.pmtnet_cmd, args.pmtnet_out,
                           args.rank_col, args.keep_temp)
    print(f"mode={args.mode}  method={args.method}  pairs={len(pairs)}")
    allrows = []
    for _, r in pairs.iterrows():
        cdr3b, pep, hla = r["cdr3b"], r["peptide"], r["hla"]
        if args.method == "alascan":
            df = alanine_scan(cdr3b, pep, hla, predict)
        else:
            df = kernelshap(cdr3b, pep, hla, predict, args.nsamples)
        tag = f"{cdr3b}__{pep}__{hla}".replace("*", "").replace(":", "")
        plot_attribution(df, f"pMTnet {args.method}: {cdr3b} vs {pep} ({hla})",
                         os.path.join(args.outdir, f"{tag}.png"), split=args.split_regions)
        top = df.sort_values("attribution", ascending=False).iloc[0]
        df.insert(0, "cdr3b", cdr3b); df.insert(1, "peptide", pep); df.insert(2, "hla", hla)
        allrows.append(df)
        print(f"  [{cdr3b} vs {pep} @ {hla}] top+ {top.residue}{top.region[:4]}{top.position + 1}")
    out = pd.concat(allrows, ignore_index=True)
    out.to_csv(os.path.join(args.outdir, "pmtnet_attribution.tsv"), sep="\t", index=False)
    swarms = plot_group_swarm(out, args.outdir)
    print(f"wrote {args.outdir}/pmtnet_attribution.tsv + per-pair PNGs"
          + (f" + {len(swarms)} per-clonotype swarm(s)" if swarms else ""))


if __name__ == "__main__":
    main()
