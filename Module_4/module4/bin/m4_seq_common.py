#!/usr/bin/env python3
"""m4_seq_common.py -- shared helpers for the Module 4 SEQUENCE arm.

Imported by m4_nettcr_predict.py, m4_pmtnet_predict.py and m4_consolidate_seq.py
(the same role mod3_common.py plays in Module 3). Nextflow puts bin/ on PATH and
the pipeline invokes every script as `python3 "$(command -v <script>)"`, which keeps
this sibling import resolvable.

Nothing here calls NetTCR or pMTnet; it is only samplesheet handling, allele/sequence
normalisation, within-clonotype percentiles and the `.summary` convention.

>>> INFERRED <<< The pairs samplesheet schema is inferred from
`generate_complete_sequences.py` + `run_all_models.sh` (the flat 31-call cartesian
product of clonotype x peptide), not from an uploaded spec. master.csv / labels.csv
were not provided. Column names are matched case-insensitively with aliases, so a
real samplesheet should slot in without editing this file.
"""
import os
import re
import sys

import pandas as pd

AA = "ACDEFGHIKLMNPQRSTVWY"
VALID_SEQ = re.compile(r"^[%s]+$" % AA)

# samplesheet column -> accepted spellings (lowercased, non-alphanumerics stripped)
PAIR_ALIASES = {
    "tcr_id":   ["tcrid", "tcr", "clonotype", "clonotypeid", "tcrname"],
    "peptide":  ["peptide", "pep", "epitope", "antigen", "peptideseq"],
    "allele":   ["allele", "hla", "mhc", "restrictingallele", "hlaallele"],
    "cdr3a":    ["cdr3a", "cdr3alpha", "cdr3α", "tcracdr3", "a3"],
    "cdr3b":    ["cdr3b", "cdr3beta", "cdr3β", "tcrbcdr3", "b3"],
    "cdr1a":    ["cdr1a", "cdr1alpha", "a1"],
    "cdr2a":    ["cdr2a", "cdr2alpha", "a2"],
    "cdr1b":    ["cdr1b", "cdr1beta", "b1"],
    "cdr2b":    ["cdr2b", "cdr2beta", "b2"],
    "tcra_seq": ["tcraseq", "tcra", "alphaseq", "tcravseq"],
    "tcrb_seq": ["tcrbseq", "tcrb", "betaseq", "tcrbvseq"],
    "v_alpha":  ["valpha", "trav", "vgenealpha", "vagene"],
    "v_beta":   ["vbeta", "trbv", "vgenebeta", "vbgene"],
    "j_alpha":  ["jalpha", "traj"],
    "j_beta":   ["jbeta", "trbj"],
    "label":    ["label", "binder", "truth", "class", "y"],
}


def _key(c):
    return re.sub(r"[^a-z0-9]", "", str(c).strip().lower())


def pick(columns, *candidates, contains=None):
    """First column in `columns` matching any candidate (loose), else a substring match."""
    low = {_key(c): c for c in columns}
    for cand in candidates:
        if _key(cand) in low:
            return low[_key(cand)]
    if contains:
        for c in columns:
            if contains in str(c).lower():
                return c
    return None


def read_table(path):
    """CSV or TSV, sniffed. Everything as str; numeric casts happen where they are meant."""
    return pd.read_csv(path, sep=None, engine="python", dtype=str, comment=None).fillna("")


def read_pairs(path, required=("tcr_id", "peptide")):
    """Load the (clonotype, peptide, allele) samplesheet and rename columns to the
    canonical names in PAIR_ALIASES. Missing optional columns are added empty, so
    downstream code can test for content rather than for existence.

    Raises SystemExit naming the offending file when a required column is absent --
    silent dropping is what the repo's other scripts deliberately avoid.
    """
    df = read_table(path)
    ren = {}
    for canon, aliases in PAIR_ALIASES.items():
        col = pick(df.columns, canon, *aliases)
        if col is not None and col not in ren:
            ren[col] = canon
    df = df.rename(columns=ren)
    for canon in PAIR_ALIASES:
        if canon not in df.columns:
            df[canon] = ""
    for c in PAIR_ALIASES:
        df[c] = df[c].astype(str).str.strip()
    missing = [c for c in required if not df[c].str.len().any()]
    if missing:
        sys.exit("[%s] missing required column(s) %s; found %s"
                 % (os.path.basename(path), missing, list(read_table(path).columns)))
    # uppercase the things that are sequences
    for c in ("peptide", "cdr3a", "cdr3b", "cdr1a", "cdr2a", "cdr1b", "cdr2b",
              "tcra_seq", "tcrb_seq"):
        df[c] = df[c].str.upper().str.replace(r"\s+", "", regex=True)
    df["allele"] = df["allele"].map(norm_allele)
    if "pair_id" not in df.columns:
        df["pair_id"] = df["tcr_id"] + "|" + df["peptide"] + "|" + df["allele"]
    return df


def norm_allele(a):
    """`A*11:01`, `A1101`, `hla-a*11:01` -> `HLA-A*11:01`.

    Both predictors want the colon-separated 4-digit form; pMTnet's HLA library and
    NetTCR's pan model are both keyed on it. An allele that does not look class I /
    class II at all is returned unchanged (and reported by the caller, not dropped).
    """
    s = str(a).strip().upper().replace(" ", "")
    if not s:
        return ""
    s = re.sub(r"^HLA[-_]?", "", s)
    m = re.match(r"^([A-Z]+[0-9]?)\*?([0-9]{2}):?([0-9]{2,3})$", s)
    if not m:
        return "HLA-" + s if not s.startswith("HLA-") else s
    return "HLA-%s*%s:%s" % (m.group(1), m.group(2), m.group(3))


def bad_sequences(series):
    """Indices whose value is non-empty but not a clean amino-acid string."""
    s = series.astype(str)
    return s[(s.str.len() > 0) & (~s.str.match(VALID_SEQ))]


def within_clonotype_percentile(df, group_col, score_col, higher_is_better=True,
                                min_peptides=3):
    """The 'common within-clonotype percentile scale' the root README specifies.

    Ranks each clonotype's peptides against each other and returns 0-100 where 100 is
    the most reactive peptide *for that clonotype*. Ranking within the clonotype is the
    point: it removes the per-clonotype offset that makes raw NetTCR scores and pMTnet
    ranks incomparable between TCRs, and it is what puts the two arms on one scale.

    Ties take the average rank. Clonotypes with fewer than `min_peptides` scored
    peptides get NaN, not a percentile: a percentile over one or two points carries no
    information and would read as a strong call downstream. Those rows are flagged by
    the caller instead.
    """
    x = pd.to_numeric(df[score_col], errors="coerce")
    if not higher_is_better:
        x = -x
    work = pd.DataFrame({"g": df[group_col].astype(str), "x": x})
    n = work.groupby("g")["x"].transform("count")
    pct = work.groupby("g")["x"].rank(method="average", pct=True) * 100.0
    pct[n < int(min_peptides)] = float("nan")
    return pct


def write_summary(path, tool, script, n_rows, extra=""):
    """Every Module 3 process emits a `.summary` naming the dispatched script and a
    count; tests and the progress bar read it. These scripts write their own so the
    Nextflow `shell:` block only has to `tee` or cat it.
    """
    line = "%s [script=%s]: %d rows" % (tool, os.path.basename(script), n_rows)
    if extra:
        line += " | " + extra
    with open(path, "w") as fh:
        fh.write(line + "\n")
    print(line)
    return line


def ensure_parent(path):
    d = os.path.dirname(os.path.abspath(path))
    if d:
        os.makedirs(d, exist_ok=True)
