Inputs (pass on the CLI):

  --pairs       REQUIRED. Samplesheet CSV, one (clonotype, peptide, allele) triple per row.
                Columns (only id, peptide and allele are required):
                  id         job id; becomes the TCRmodel2 --job_id and names every output
                  tcr_id     clonotype name, for grouping in the evidence table
                  cdr3a      CDR3-alpha, passed to interface_hydrophobicity.py --cdr3a
                  cdr3b      CDR3-beta,  passed to interface_hydrophobicity.py --cdr3b
                  trav/traj/trbv/trbj   V/J genes; with --run_stitchr these build the chains
                  tcra_seq   full TCR-alpha variable sequence (ANARCI trims it)
                  tcrb_seq   full TCR-beta variable sequence
                  peptide    the epitope
                  allele     the restricting allele, e.g. A*11:01 or HLA-A*11:01
                  mhca_seq   MHC alpha sequence; left blank it is resolved from --mhc_table
                  mhcb_seq   MHC beta sequence; set it (class II) and the drivers switch to
                             the class II path, which requires an 11-mer peptide
                  label      positive/negative or any design label; carried through
                See pairs_example.csv, which is the first three rows of run_all_models.sh.

  --mhc_table   allele -> MHC sequence table. Defaults to assets/mhc_sequences.tsv, which
                holds the two alleles that generate_complete_sequences.py hardcoded
                (A*11:01, A*33:03) plus the A*02:01 of the flu control in run_tcrmodel.sh.
                Adding an allele is a row here, not a code edit. An allele that is neither
                in the table nor carried on the samplesheet is a hard error: substituting a
                different one would silently change which complex gets modelled.

  --ori_db      REQUIRED (unless --dry_run). AlphaFold database directory: pdb_mmcif/ and
                params/. run_all_models.sh passed the absolute path
                /home/ubuntu/neoantigen_pipeline/tcrmodel2/scripts here.
  --tp_db       REQUIRED (unless --dry_run). TCRmodel2 TCR-pMHC database: uniref90.tcrmhc.fasta,
                mgnify.fasta, small_bfd.tcrmhc.fasta, pdb_seqres.txt, uniprot.tcrmhc.fasta.
  --tcrmodel2_scripts
                a checkout of the TCRmodel2 `scripts/` package (parse_tcr_seq, pdb_utils,
                pmhc_templates, seq_utils, tcr_utils). All three drivers import it and it is
                NOT vendored in this repo; the modelling processes put this on PYTHONPATH.

  --groups      optional TSV (id, group, type) pairing each complex with its control, for
                the positive-vs-control panel of the interface figures. Without it that one
                panel is skipped rather than drawn from a hardcoded eight-complex mapping,
                which is what run_pyrosetta.py did.

  --stag_score_script / --stag_probabilities
                the STAG-LLM arm. Neither the scorer nor the graph builder it needs was
                uploaded, so with neither flag the arm is skipped and the evidence table
                simply carries no STAG column. See bin/README.txt.

  -entry SAMPLESHEET inputs: --labels (the clonotype x peptide design), --master
                (per-clonotype metadata keyed on CDR3b), --tcr_db (cdr3b -> sequences),
                --allele_map (peptide -> allele) or --allele.

NO_MASTER / NO_TCR_DB / NO_ALLELE_MAP / NO_GROUPS / NO_STATS / NO_ENERGETICS / NO_CONTACTS /
NO_STAG / NO_PAIRS / NO_ORI_DB / NO_TP_DB / NO_TCRMODEL2_SCRIPTS are empty sentinels standing for
"optional input not given" (distinct names avoid staged-filename collisions where two
processes would otherwise stage the same sentinel). Do not remove.
