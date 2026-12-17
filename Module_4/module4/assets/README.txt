Inputs (pass on the CLI):

  --consolidated  The normal input. m4_consolidate_seq.py's table from the SEQUENCE arm;
                SELECT_CONTROLS picks each clonotype's top --n_positive and bottom
                --n_negative pairs, which is how the module is specified: the structural
                approach models "2 positive & 2 negative controls identified in the
                sequence-based approach". Characterised positive controls
                (is_positive_control=1) are always kept, and --keep_peptides forces others
                in by sequence. Pairs the sequence arm could not place are reported and
                skipped rather than treated as negative controls.

  --pairs       The alternative to --consolidated, for modelling an explicit set.
                Samplesheet CSV, one (clonotype, peptide, allele) triple per row.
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
  --tcrmodel2_data / --tcrmodel2_scripts
                see the entries further down. The TCRmodel2 `scripts/` package itself
                (parse_tcr_seq, pdb_utils, pmhc_templates, seq_utils, tcr_utils) IS
                vendored at bin/scripts/, so --tcrmodel2_scripts is only an overlay for
                the mhc_hmm/*.hmm profiles; --tcrmodel2_data supplies the data/ tree.

  --run_tcren / --tcren_potential
                TCRen is this arm's SCORING step and is on by default, but --tcren_potential
                has no default: the package ships several potential matrices
                (native141226, released_tcren2, original_tcren, karnaukhov2022) and only the
                archived original_tcren corresponds to the published benchmark, so an
                unpinned matrix makes scores incomparable between runs. The `tcren_published`
                profile sets it. --tcren_cache should point at a writable, persistent
                directory, since TCRen fetches reference assets on first use.

  --run_pyrosetta
                OFF by default. PyRosetta interface QC (relaxed PDB, interface dG, BSA, Sc,
                PackStat): it asks whether a predicted complex is a physically sensible
                interface, which belongs beside pLDDT, not whether the TCR recognises the
                peptide. Needs a PyRosetta licence and hours of CPU per structure.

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

  --seq_pairs   runs the SEQUENCE arm here, which is the deck's order: NetTCR-2.2 and
                pMTnet score every clonotype x peptide pair, m4_consolidate_seq.py puts
                them on one within-clonotype percentile scale, and SELECT_CONTROLS then
                picks the top --n_positive / bottom --n_negative per clonotype for the
                structure arm. --seq_pairs, --consolidated and --pairs are three ways into
                the same DAG and are mutually exclusive.

  --nettcr_repo / --pmtnet_repo / --pmtnet_library
                the two predictors' checkouts. Neither is vendored (NetTCR-2.2 and pMTnet
                are separate projects with their own weights); without them the predict
                steps fail naming what is missing rather than inventing scores.

  --controls    labelled controls, in the shape Ashwin's own diagnostics script reads:
                columns cdr3b, peptide, label, and optionally tcr_id, hla and panel.
                Supplying it turns on CONTROL_DIAGNOSTICS and gives SEQ_CONCORDANCE its
                cognate pairs. Give each TCR ONE panel (or one restricting HLA): the
                diagnostics script draws a figure per panel so the canonical A*02:01 flu
                control is not pooled with the non-canonical antigens, and a TCR carrying
                two panel values keeps only the first. The concordance step receives the
                positives-only projection of this file, because its own --controls means
                "cognate pairs" and it treats every row as a positive.

  --run_shap    pMTnet explainability: per-position attribution over CDR3b x peptide by
                alanine scan (default) or KernelSHAP. With --pmtnet_repo and
                --pmtnet_library it calls the real model; without them it runs
                --shap_mode demo on a transparent stand-in and records that in its summary,
                so a demo run cannot be mistaken for a pMTnet run.

  --tcrmodel2_data
                the TCRmodel2 data/ tree. pmhc_templates.py opens
                data/templates/nr_cls_I_complexes.txt and data/templates/pdb/*.pmhc.pdb,
                and parse_tcr_seq.py greps data/databases/pdb_seqres.txt, all by paths
                RELATIVE TO THE WORKING DIRECTORY, so this is staged as ./data rather than
                passed as a flag. Not the same thing as --ori_db or --tp_db.

  --tcrmodel2_scripts
                now only an OVERLAY. The five Python modules the drivers import are
                vendored at bin/scripts/; what is still missing from that folder is
                mhc_hmm/{classI,classII_alpha,classII_beta}.hmm, which seq_utils.trim_mhc
                needs to trim an over-long MHC sequence. Point this at a TCRmodel2 checkout
                to supply them. Files already vendored are never overwritten.

NO_MASTER / NO_TCR_DB / NO_ALLELE_MAP / NO_GROUPS / NO_STATS / NO_ENERGETICS / NO_CONTACTS /
NO_STAG / NO_PAIRS / NO_ORI_DB / NO_TP_DB / NO_TCRMODEL2_SCRIPTS / NO_TCRMODEL2_DATA /
NO_TCREN / NO_TCREN_PEPTIDES / NO_NETTCR_REPO / NO_PMTNET_REPO / NO_PMTNET_LIBRARY /
NO_CDR12 / NO_CONTROLS are empty sentinels standing for
"optional input not given" (distinct names avoid staged-filename collisions where two
processes would otherwise stage the same sentinel). Do not remove.
