bin/ — scripts on PATH (Nextflow adds bin/ automatically). All are invoked as
`python3 $(command -v <script>)` by the pipeline, which is robust to a bad or blank
shebang and keeps sibling imports resolvable (m4_stitchr_fill.py and
m4_build_samplesheet.py import SAMPLESHEET_COLUMNS from m4_resolve_mhc.py).

UPLOADED (real, unmodified):
  run_tcrmodel2.py            TCRmodel2 driver for the full TCR–pMHC complex. absl flags:
                              --output_dir --job_id --tcra_seq --tcrb_seq --pep_seq
                              --mhca_seq [--mhcb_seq] [--relax_structures]
                              [--max_template_date] [--ignore_pdbs_string] --tp_db --ori_db.
                              Writes <output_dir>/<job_id>/ with ranked_{0..4}.pdb,
                              statistics.json (ranking_confidence, plddt, ptm, iptm,
                              tcr-pmhc_iptm, cdr3a/b_plddt, IpLDDT, template names) and
                              tcr_seqs.json. Renumbers chains to A=MHC, C=peptide, D/E=TCRa/b.
  run_tcrmodel2_ub_pmhc.py    same, unbound pMHC only (no TCR).
  run_tcrmodel2_ub_tcr.py     same, unbound TCR only (no pMHC).
  run_alphafold_tcrmodel2.3.py  DeepMind's run_alphafold.py as patched by TCRmodel2
                              (--use_custom_templates, --msa_mode, --gen_feats_only,
                              --substitute_msa, --has_gap_chn_brk, ...). The three drivers
                              subprocess into it; it is not called directly by the pipeline.
  interface_hydrophobicity.py CDR3-focused contact map + interface metrics. Real CLI:
                              <pdb> --mhc-chains --peptide-chains --tcr-chains --cdr3a
                              --cdr3b [--cutoff --hbond-cutoff --saltbridge-cutoff --label
                              --append-metrics --outdir --list-chains]. Writes
                              <stem>_interface_contacts.tsv, <stem>_interface_metrics.tsv,
                              <stem>_interface_full.png, <stem>_cdr3_peptide.png,
                              <stem>_colour_by_hydrophobicity.pml. Needs biopython
                              (PDB + SASA), numpy, pandas, matplotlib.

WRITTEN FOR THE PIPELINE (replacing scripts that could not be processes as uploaded):
  m4_build_samplesheet.py     replaces generate_complete_sequences.py. That script joined
                              master.csv + labels.csv against a hardcoded three-entry
                              TCR_SEQUENCE_DB and a two-allele MHC_SEQUENCE_DB, chose the
                              allele with an inline `A*11:01 if peptide in [...] else
                              A*33:03`, and emitted run_all_models.sh — 31 sequential driver
                              calls. Nextflow replaces the emitted script; the sequence and
                              allele tables become inputs (--tcr-db, --allele-map).
  m4_stitchr_fill.py          replaces stitchr.sh, which held two hand-written
                              `stitchr -v TRAV8-3 -j TRAJ39 -cdr3 ...` calls. Fills
                              tcra_seq/tcrb_seq for every samplesheet row carrying V/J/CDR3.
                              `stitchrdl` must have been run once for the IMGT data; nothing
                              is invented if stitchr is missing — the run fails naming the rows.
  m4_resolve_mhc.py           allele -> MHC sequence from assets/mhc_sequences.tsv. An
                              unresolvable allele is an error, never a fallback to another one.
  m4_relax_score.py           replaces run_pyrosetta.py, per structure. That script had no
                              CLI: base_dir="experiment", an eight-folder hardcoded list and
                              the interface fixed at "DE_CA". Same metrics and column names
                              (Interaction_dG_(REU), BSA, Shape_Complementarity_(Sc),
                              PackStat_Score); --pdb --label --interface --out --relaxed-out.
                              NEEDS PYROSETTA, which is licensed — see the conda profile.
  m4_interface_plots.py       the four figures that run_pyrosetta.py drew at the end of its
                              loop, moved to the collected table. Its plot 4 keyed off two
                              hardcoded dicts naming eight complexes and would have drawn an
                              all-NaN panel for any other run; the pairing is now an optional
                              --groups table and the panel is skipped without one.
  m4_stag_logit.py            replaces get_logit_dataframe.py, which hardcoded one run's STAG
                              probabilities (8 groups x 5 ranked models) and logit-transformed
                              them. Same output columns; the probabilities are now an input.
  m4_collect.py               joins statistics.json, the PyRosetta row, the contact metrics,
                              the STAG logits and the samplesheet into
                              module4_structure_evidence.tsv. Per the README the arms are
                              reported side by side, so there is deliberately no combined
                              score column.

NOT IN THIS REPO — real gaps, and what each one blocks:

  1. The TCRmodel2 `scripts/` package: parse_tcr_seq, pdb_utils, pmhc_templates, seq_utils,
     tcr_utils. All three drivers `from scripts import ...` it at module level, so they do
     not even import without it. Point --tcrmodel2_scripts at a checkout; the modelling
     processes prepend it to PYTHONPATH. Until it is supplied, MODEL_TCRMODEL2 runs only
     under -stub or --dry_run.

  2. The STAG-LLM scoring step. The README names STAG-LLM as the structure arm's reactivity
     score, but no scorer was uploaded. check_contacts.sh shows the input is pickled
     hetero-graphs under hetero_edge_graphs/ keyed
     <peptide>_<cdr3a>_<cdr3b> with tcr2pep / tcr2hla edge indices — so the graph BUILDER is
     missing too. get_logit_dataframe.py hardcoded the resulting probabilities.
     SCORE_STAG_LLM therefore assumes only a minimal contract — `<script> --pdb <ranked_N.pdb>...
     --id <job id> --out <tsv with a probability column>` — and runs only when
     --stag_score_script is given. Adjust that process's shell block to the real CLI when the
     scorer arrives. --stag_probabilities feeds probabilities in directly meanwhile.

  3. TCRen. The README names it for interface ddG and packing; the uploaded energetics is
     PyRosetta's InterfaceAnalyzerMover + ShapeComplementarityFilter. This module implements
     what was uploaded. If TCRen is still intended it is a second process alongside
     RELAX_SCORE_PYROSETTA, not a replacement for it, since the two scores are not comparable.

  4. The sequence arm: NetTCR-2.2 and pMTnet, and the consolidation onto a common
     within-clonotype percentile scale. Nothing uploaded. It is not in this file at all —
     the README keeps the arms separate, so it belongs in its own sub-workflow.

  5. master.csv / labels.csv themselves (the clonotype x peptide design). The only evidence
     of the design is the 31 inlined calls in run_all_models.sh; assets/pairs_example.csv is
     the first three of them, with the CDR3s read back off the variable sequences.

  6. check_contacts.sh is not wrapped. It is ad-hoc QC over $HOME-relative paths (peptide↔TCR
     neighbour counts across ranked_{0..4} and the edge-index shapes of a pickled graph);
     INTERFACE_CONTACTS computes the contact side of it properly, and the graph side needs (2).
