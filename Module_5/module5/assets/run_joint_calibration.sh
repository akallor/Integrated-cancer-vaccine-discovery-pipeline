#!/usr/bin/env bash


python joint_llr_calibration.py \
  --bg-mhc mhcflurry_presentation_output_positive.tsv mhcflurry_presentation_output_negative.tsv \
  --bg-prime prime_set_res_1.txt --iedb tcell_table_export_1790604492.tsv \
  --panel-mhc panel_mhcflurry.tsv --panel-prime prime_set_res_1.txt \
  --mhc-col presentation_percentile --allele "HLA-A*11:01" \
  --gates panel_gates.tsv --out joint_llr.tsv --plot joint_llr.png
