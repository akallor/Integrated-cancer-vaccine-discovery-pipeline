#!/bin/bash -ue
set -euo pipefail
python3 "$(command -v m4_resolve_mhc.py)"         --pairs "pairs_unknown_allele.csv" --mhc-table "mhc_sequences.tsv" --out resolved_pairs.csv
NR=$(( $(wc -l < resolved_pairs.csv) - 1 ))
echo "RESOLVE_MHC [script=m4_resolve_mhc.py]: ${NR} row(s) resolved against mhc_sequences.tsv"         | tee resolve_mhc.summary
