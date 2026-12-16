#!/usr/bin/env bash

#Calculate ligand atlas distance

#python3 ligand_atlas_distance.py --atlas hla_ligand_atlas_data/HLA_peptides.tsv \
#         --peptide-file mmc4_peps.txt \
#         --out atlas_distance_mmc4.tsv \
#         --plot atlas_distance_plot_mmc4.png \
#         --fasta-out atlas_mmc4.fasta



#Calculate human proteome distance

python3 nearest_self_distance.py --peptide-file mmc4_peps.txt \
      --proteome uniprotkb_proteome_UP000005640_AND_revi_2026_09_01.fasta \
      --out self_distance_mmc4.tsv --plot self_distance_mmc4.png
