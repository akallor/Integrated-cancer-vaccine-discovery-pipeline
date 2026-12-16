#!/usr/bin/env python

import pandas as pd
from mhcflurry import Class1PresentationPredictor

# 1. Load the presentation predictor
print("Loading MHCflurry class I presentation models...")
predictor = Class1PresentationPredictor.load()

# 2. Read your tab-separated input file
input_file = "mmc4_pep_hla.tsv"
output_file = "mhcflurry_presentation_output_mmc4.tsv"
print(f"Reading data from {input_file}...")
df = pd.read_csv(input_file, sep='\t')
df['length'] = df['Epitope'].apply(lambda x:len(x))
df = df[df.length < 15]

results = []
print("Running presentation score predictions...")

for index, row in df.iterrows():
    # Run prediction for a single row sample
    res_df = predictor.predict(
        peptides=[row['Epitope']],
        alleles=[row['MHC']],  # Direct list passing works for single samples
        include_affinity_percentile=True,
        verbose=0  # Suppress internal progress bars for cleaner terminal logs
    )
    
    # Store the result row
    if not res_df.empty:
        results.append(res_df.iloc[0])

predictions = pd.DataFrame(results)

# 4. Save results to a new TSV file
predictions.to_csv(output_file, sep='\t', index=False)
print(f"Done! Full presentation table saved to {output_file}")

# Preview the output table columns
print("\nPreview of presentation output:")
print(predictions[['peptide', 'best_allele', 'affinity', 'affinity_percentile', 'processing_score', 'presentation_score']].head())





