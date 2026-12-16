bin/ — scripts on PATH (Nextflow adds bin/ automatically). All are invoked as
`python3 "$(command -v <script>)"` by the pipeline, as in Module_3: robust to a bad or
blank shebang line, and sibling imports stay resolvable.

UPLOADED (real, unchanged — they already had argparse CLIs):
  nearest_self_distance.py      --peptide-file <f> --proteome <fasta> --out <tsv>
                                [--peptides ... --plot --chunk]
                                Exhaustive vectorised BLOSUM62 scan of every same-length
                                proteome window. Deliberately not BLAST, whose
                                short-alignment heuristics are the artefact to avoid.
  ligand_atlas_distance.py      --atlas <tsv> --peptide-file <f> --out <tsv>
                                [--plot --fasta-out --seq-col --class-col --class1-maxlen
                                 --label-col]
                                Same scan against the HLA Ligand Atlas. Class I and II
                                tracks are kept strictly separate and never pooled.
  anchor_aware_mismatch.py      --table <self_|atlas_distance.tsv> --out <tsv>
                                [--plot --secondary-anchors --target-col --query-col
                                 --label-col]
                                Anchor (P2, P-omega, optionally P1/P3) vs TCR-facing
                                mismatches -> HIGH/MEDIUM/LOW cross-reactivity risk.
                                Auto-detects nearest_self_peptide / nearest_peptide*, so
                                one process serves both distance axes.
  joint_llr_calibration.py      --bg-mhc <1+ tsv> --bg-prime <f> --iedb <f> --panel-mhc <f>
                                --panel-prime <f> --mhc-col --prime-col --prime-binding-col
                                --allele [--gates --q-max --self-min --binding-max
                                 --conflict --floor --out --plot]
                                THE HEADLINE OUTPUT. One joint logistic fit on
                                log10(MHCflurry %) + log10(PRIME %Rank) -- joint because
                                PRIME already embeds presentation, so separate fits would
                                double-count. LLR = logit - log(prior/(1-prior)).
                                GATE -> SCORE -> ABSTAIN (LLR = 0 off the calibrated allele).
  tesla_calibration.py          --tesla <xlsx|tsv>+ [--scores --tesla-cols --pipeline-cols
                                 --log-cols --folds --out --metrics-out --plot]
                                Alternative arm on TESLA's validated neoepitopes.
                                GroupKFold by patient (stops HLA/TIL leakage); PR-AUC
                                reported beside ROC-AUC because the validation rate is ~4-6%.
  plot_self_distance_dumbell.py --table self_distance.tsv [--top --label-col --out --cmap
                                 --title]
  plot_PRIME_heatmap.py         --prime <f> --positives <f>+ [--rank-col --restriction-map
                                 --vmin --vmax --title --out]
  module5_summary_heatmaps.py   --table <ranked csv> [--outdir --foreignness-col
                                 --dissimilarity-col --floor --atlas-hits]

UPLOADED + CLI ADDED (hardcoded filenames replaced by argparse; logic unchanged):
  merge_panel_tables.py   --self-distance <f> --atlas-distance <f> --panel-mhc <f>
                          [--group-fdr --qvalue-col --allele-col --out]
                          Builds panel_gates.tsv, the gate table joint_llr_calibration.py
                          --gates consumes. Was: four hardcoded filenames, no CLI.
  merge_tesla_inputs.py   --tesla <f> --prime <f> --mhcflurry <f>
                          [--self-distance --atlas-distance --pmhc-col --epitope-col
                           --mhc-allele-col --out]
                          Builds my_scores.tsv for the TESLA arm. Keeps the own-allele
                          PRIME column selection (%Rank_A0201, not best-of-N). Was: six
                          hardcoded filenames, no CLI.
  new_mhcflurry_run.py    --input <f> [--peptide-col --allele-col --min-len --max-len
                           --out --sep --dry-run]
                          MHCflurry presentation per single-allele genotype. --dry-run
                          prints the per-allele plan without loading the models.
                          Was: two hardcoded filenames, no CLI.

PROVIDED HERE (inferred, replace with your own if you have one):
  fetch_hla_ligand_atlas.py --release <rel> --out <tsv> [--base-url --file --url --min-len]
                          Generalised from get_hla_ligand.py, which streamed one release
                          and grepped a single sequence (its query was still the
                          YOUR_SEQUENCE_HERE placeholder). Needs network.

KEPT FOR REFERENCE, NOT DISPATCHED:
  get_hla_ligand.py                      the 11-line original of the fetch step.
  run_mhcflurry_predictor_standalone.py  row-wise MHCflurry over a peptide/allele TSV. It
                          emits best_allele, i.e. best-of-N presentation scores, which are
                          not comparable across rows and would go straight into the
                          logistic fit. new_mhcflurry_run.py (per single-allele genotype)
                          is the one the pipeline uses; joint_llr_calibration.py itself
                          refuses to mix MHCflurry output types.

MISSING, by design of the evidence rather than the code (see assets/README.txt):
  PRIME has no wrapper here, yet every calibration and the PRIME heatmap consume its
  output; and antigen.garnish's foreignness/dissimilarity call is absent while
  module5_summary_heatmaps.py requires those columns. Both are supplied as input files.
