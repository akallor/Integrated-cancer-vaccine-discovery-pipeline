#!/usr/bin/env bash


#python3 tesla_calibration.py --tesla mmc4.xlsx --scores my_scores.tsv \
#  --tesla-cols FOREIGNNESS AGRETOPICITY BINDING_STABILITY TUMOR_ABUNDANCE \
#  --pipeline-cols presentation_percentile prime_rank self_distance atlas_distance_classI \
#  --log-cols TUMOR_ABUNDANCE presentation_percentile prime_rank \
#  --out tesla_llr.tsv --plot tesla_calibration.png




#Refitting without foreignness/self_distance

python3 tesla_calibration.py --tesla mmc4.xlsx --scores my_scores.tsv \
  --tesla-cols AGRETOPICITY BINDING_STABILITY TUMOR_ABUNDANCE \
  --pipeline-cols presentation_percentile prime_rank atlas_distance_classI \
  --log-cols TUMOR_ABUNDANCE presentation_percentile prime_rank \
  --out tesla_llr_refit.tsv --plot tesla_calibration_refit.png
