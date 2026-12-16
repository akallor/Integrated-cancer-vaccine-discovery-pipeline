#!/usr/bin/evn python


import pandas as pd

# Define the base data release path
base_url = 'http://hla-ligand-atlas.org/rel/2020.12/'

# Stream the peptides table directly into a dataframe
peptides_df = pd.read_csv(base_url + 'peptides.tsv.gz', sep='\t')

# Query example: Filter for a specific target peptide sequence
result = peptides_df[peptides_df['peptide_sequence'].str.contains("YOUR_SEQUENCE_HERE", na=False)]
print(result.head())

