#!/usr/bin/env nextflow
// ===============================================================================
//  Module_4.nf  --  TCR reactivity prediction (Module 4): BOTH ARMS
// -------------------------------------------------------------------------------
//  Per the root README and the Aureon meeting 4 deck (29/09/2026, slides 11 and 18),
//  Module 4 has two arms whose results are reported SIDE BY SIDE and are deliberately
//  NOT collapsed into a single reactive / not-reactive call:
//
//    SEQUENCE ARM (runs first)
//      NetTCR-2.2 and pMTnet score every clonotype x peptide x allele pair; the two
//      are consolidated onto one within-clonotype percentile scale; cross-tool
//      concordance and labelled-control diagnostics are drawn beside them, with
//      optional per-position pMTnet attribution over CDR3b x peptide.
//
//    STRUCTURE AND ENERGETICS ARM (models what the sequence arm selected)
//      TCRmodel2 builds the pMHC-TCR interface from CDR3a/b, TCRa/b and MHC
//      sequences; TCRen scores the interface; interface hydrophobicity is mapped
//      per contact; STAG-LLM scores reactivity from the predicted structures.
//      Model confidence is pLDDT. PyRosetta interface QC is optional and off by
//      default. NEITHER TCRen NOR PyRosetta PRODUCES A ddG -- see bin/README.txt.
//
//  THREE WAYS IN, mutually exclusive:
//    --seq_pairs     run the sequence arm here, then model the top --n_positive /
//                    bottom --n_negative pairs per clonotype. This is the deck's order.
//    --consolidated  start from a sequence-arm table you already have.
//    --pairs         name the complexes to model yourself and skip the selection.
//
//  WHAT THIS REPLACES
//    run_all_models.sh            31 sequential `run_tcrmodel2.py` calls with all four
//                                 sequences inlined -- the flat enumeration of
//                                 (clonotype x peptide x allele). That enumeration is
//                                 now --pairs, a samplesheet channel.
//    generate_complete_sequences.py  emitted that shell script from a hardcoded
//                                 3-entry TCR_SEQUENCE_DB and a 2-allele
//                                 MHC_SEQUENCE_DB. The sequence tables are now
//                                 assets/inputs (see -entry SAMPLESHEET), and the
//                                 allele comes from the samplesheet, not an inline
//                                 peptide test.
//    run_pyrosetta.py             hardcoded base_dir="experiment" + an 8-folder loop;
//                                 now one task per structure (bin/m4_relax_score.py),
//                                 with the plots moved to the collected table.
//    run_interface_hydrophobicity.sh  one example invocation; now one task per structure.
//    stitchr.sh                   two hand-written stitchr calls; now STITCHR over the
//                                 samplesheet's V/J/CDR3 columns.
//    run_pmtnet.sh                one pMTnet call on a fixed input; now PREDICT_PMTNET
//                                 over the samplesheet (--pmtnet_repo, --pmtnet_library).
//    run_pmtnet_shap.sh           now PMTNET_SHAP (--run_shap).
//    run_module_4_concordance_v2.sh / run_plot_diagnostics.sh
//                                 now SEQ_CONCORDANCE and CONTROL_DIAGNOSTICS, which
//                                 run the same two scripts those wrappers called.
//
//  VENDORED IN bin/ (unmodified; see bin/README.txt for provenance)
//    bin/scripts/                 the TCRmodel2 `scripts/` package -- parse_tcr_seq,
//                                 pdb_utils, pmhc_templates, seq_utils, tcr_utils --
//                                 which all three drivers import at module level, plus
//                                 the two JSON parsers and DeepMind's database fetchers.
//    module_4_concordance.py      Ashwin's cross-tool concordance (vendored under the
//                                 name its sibling imports, not as _v2).
//    module_4_control_diagnostics.py   Ashwin's labelled-control diagnostics. Needs the
//                                 one above beside it: it imports it by module name.
//    pmtnet_shap.py               pMTnet per-position attribution.
//    Both concordance scripts need SciPy, which nothing else in this module does.
//
//  Real script interfaces (from the uploaded code):
//    run_tcrmodel2.py  --output_dir --job_id --tcra_seq --tcrb_seq --pep_seq --mhca_seq
//                      [--mhcb_seq] [--relax_structures] [--max_template_date]
//                      [--ignore_pdbs_string] --tp_db <TCR-pMHC db> --ori_db <AlphaFold db>
//                      (absl flags, so `--flag=value`). Writes <output_dir>/<job_id>/ with
//                      ranked_{0..4}.pdb, statistics.json, tcr_seqs.json.
//    run_tcrmodel2_ub_pmhc.py / run_tcrmodel2_ub_tcr.py   same flags minus the TCR / pMHC half.
//    interface_hydrophobicity.py  <pdb> --mhc-chains --peptide-chains --tcr-chains
//                      --cdr3a --cdr3b [--cutoff --hbond-cutoff --saltbridge-cutoff
//                      --label --append-metrics --outdir]
//
//  STILL EXTERNAL -- real gaps, not oversights (see bin/README.txt):
//    * The TCRmodel2 DATA tree and the mhc_hmm profiles. pmhc_templates.py reads
//      data/templates/*, parse_tcr_seq.py greps data/databases/pdb_seqres.txt and
//      seq_utils.trim_mhc opens scripts/mhc_hmm/*.hmm, all by paths RELATIVE TO THE
//      WORKING DIRECTORY. Pass --tcrmodel2_data for the data tree, and
//      --tcrmodel2_scripts to overlay the HMM profiles onto the vendored package.
//      Separately --ori_db (pdb_mmcif + AlphaFold params) and --tp_db (the TCR-pMHC
//      fasta databases); bin/scripts/download_*.sh fetch those and need aria2c.
//      `--dry_run` reports which of the three it found, before you commit a GPU.
//    * The NetTCR-2.2 and pMTnet checkouts and pMTnet's trained library
//      (--nettcr_repo, --pmtnet_repo, --pmtnet_library). Separate projects with their
//      own weights, so they are not vendored. PMTNET_SHAP is the one step that
//      degrades rather than fails: without a pMTnet install it runs --shap_mode demo
//      on a stand-in and writes that mode into its summary.
//    * The STAG-LLM scoring script. check_contacts.sh shows its input is pickled
//      hetero-graphs under hetero_edge_graphs/, but neither the graph builder nor the
//      scorer was supplied, and get_logit_dataframe.py hardcoded one run's output
//      probabilities. Supply a scorer with --stag_score_script, or feed probabilities
//      straight in with --stag_probabilities; without either, the STAG arm is skipped
//      and the evidence table simply has no STAG column.
//    * A TCRen potential matrix (--tcren_potential). It has no default on purpose:
//      only the archived original_tcren matches the published benchmark, and an
//      unpinned matrix makes scores incomparable between runs.
//
//  The absolute /home/ubuntu paths that run_all_models.sh passed as --ori_db are now
//  --ori_db / --tp_db params with checkIfExists.
//
//  RUN:
//    # both arms, the deck's order:
//    nextflow run Module_4.nf \
//      --seq_pairs pairs.csv --controls controls_labelled.csv \
//      --nettcr_repo /opt/NetTCR-2.2 --pmtnet_repo /opt/pMTnet --pmtnet_library /opt/pMTnet/library \
//      --ori_db /data/alphafold --tp_db /data/tcrmodel2/databases \
//      --tcrmodel2_data /opt/tcrmodel2/data --tcrmodel2_scripts /opt/tcrmodel2/scripts \
//      --tcren_potential original_tcren
//
//    # whole DAG, no GPU and no external tools:
//    nextflow run Module_4.nf -stub --pairs assets/pairs_example.csv --ori_db . --tp_db .
//
//    # the sequence arm alone, stopping at its consolidated table:
//    nextflow run Module_4.nf -entry SEQ --seq_pairs pairs.csv --controls controls_labelled.csv
//
//    # re-run only the figures on an existing evidence table:
//    nextflow run Module_4.nf -entry PLOTS --evidence results_module4/evidence/module4_structure_evidence.tsv
//
//    # build a samplesheet from the clonotype x peptide design:
//    nextflow run Module_4.nf -entry SAMPLESHEET --labels labels.csv --master master.csv
// ===============================================================================

nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------- params
params.pairs              = null   // samplesheet CSV: one (clonotype, peptide, allele) per row
params.consolidated       = null   // m4_consolidate_seq.py output; the structure arm selects from it
params.n_positive         = 2      // per clonotype, highest-percentile pairs to model (deck: 2)
params.n_negative         = 2      // per clonotype, lowest-percentile pairs to model  (deck: 2)
params.keep_peptides      = null   // comma-separated peptides to model whatever their percentile
params.mhc_table          = null   // allele -> MHC sequence table; default assets/mhc_sequences.tsv
params.ori_db             = null   // AlphaFold database (pdb_mmcif + params) -- was /home/ubuntu/...
params.tp_db              = null   // TCRmodel2 TCR-pMHC database
// The TCRmodel2 `scripts/` package IS vendored, at bin/scripts/. This param is only an
// overlay for the parts of that folder that are not .py/.sh and so were not supplied:
// scripts/mhc_hmm/{classI,classII_alpha,classII_beta}.hmm, which seq_utils.trim_mhc reads.
params.tcrmodel2_scripts  = null
// pmhc_templates.py reads data/templates/nr_cls_{I,II}_complexes.txt and
// data/templates/pdb/*.pmhc.pdb by a path RELATIVE TO THE WORKING DIRECTORY, and
// parse_tcr_seq.get_seq greps data/databases/pdb_seqres.txt the same way. So the
// TCRmodel2 data/ tree has to be staged as ./data, which is what this param is for.
params.tcrmodel2_data     = null
params.evidence           = null   // for -entry PLOTS: an existing evidence table
params.stats_glob         = null   // for -entry PLOTS: glob of <id>_statistics.json
params.stag_logits        = null   // for -entry PLOTS: an existing stag_logit_values_per_tcr.tsv
params.groups             = null   // id/group/type table for the positive-vs-control panel

// ---- sequence arm (runs FIRST; the structure arm models what it selects) ----
params.seq_pairs          = null   // clonotype x peptide x allele pairs for NetTCR + pMTnet
params.run_nettcr         = true
params.run_pmtnet         = true
params.nettcr_repo        = null   // NetTCR-2.2 checkout (contains src/predict.py)
params.nettcr_model_type  = 'pan'
params.nettcr_extra       = ''
params.pmtnet_repo        = null   // pMTnet checkout (contains pMTnet.py)
params.pmtnet_library     = null   // pMTnet -library directory
params.pmtnet_extra       = ''
params.cdr12_table        = null   // v_gene,cdr1,cdr2 table for NetTCR's missing loops
params.min_peptides       = 3      // fewest scored peptides a clonotype needs for a percentile
params.pct_high           = 75.0
params.pct_low            = 25.0
params.controls           = null   // labelled controls -> the diagnostics step runs
params.run_concordance    = true   // the deck's cross-tool concordance figures
// the flags below are module_4_concordance.py's and module_4_control_diagnostics.py's
// own, kept at those scripts' defaults; see bin/README.txt for what each gates
params.collapse_hla       = 'best' // best | keep -- reduce a pair scored under several HLAs
params.expected_hla       = null   // comma-separated; pMTnet rows on any other HLA are
                                   // marked invalid and dropped from concordance
params.reactive_threshold = 0.5    // within-CDR3 percentile at/above which a pair is "reactive"
params.nettcr_sim_min     = 0.95   // training-similarity below which NetTCR is out of distribution
params.nettcr_binder_pct  = 5.0    // NetTCR percentile_rank (percent) for a binder call
params.pmtnet_binder_rank = 0.02   // pMTnet rank (fraction) for a binder call
params.diagnostics_scale  = 'both' // raw | rank | both -- the ridgeline x-axis
params.diagnostics_boundary = 'median'  // median | half -- the ridgeline dividing line
params.kappa_pred         = 20.0   // concentration of the predictor's Beta posterior
// pMTnet explainability: per-position attribution over CDR3b x peptide
params.run_shap           = false
params.shap_pairs         = null   // pairs to explain; defaults to the selected controls
params.shap_method        = 'alascan'   // or kernelshap (slow)
params.shap_nsamples      = 2000
params.shap_mode          = null   // 'pmtnet' when a repo is given, else 'demo'

// -entry SAMPLESHEET
params.labels             = null   // the clonotype x peptide design
params.master             = null   // per-clonotype metadata keyed on CDR3b
params.tcr_db             = null   // cdr3b -> tcra_seq/tcrb_seq table
params.allele_map         = null   // peptide -> restricting allele table
params.allele             = null   // one restricting allele for every row

// modelling
params.relax_structures   = false  // AlphaFold amber minimisation (slow; needs GPU relax off)
params.max_template_date  = '2100-01-01'
params.ignore_pdbs        = null   // comma-separated pMHC template PDBs to exclude
params.unbound_refs       = false  // also model the unbound pMHC and unbound TCR
params.run_stitchr        = false  // fill TCRa/b from V/J/CDR3 with stitchr
params.stitchr_species    = 'HUMAN'

// scoring
params.interface          = 'DE_CA'  // PyRosetta interface: TCR (D,E) vs peptide+MHC (C,A)
params.mhc_chains         = 'A'      // TCRmodel2 renumbers to A=MHC, C=peptide, D/E=TCRa/b
params.peptide_chains     = 'C'
params.tcr_chains         = 'D E'
params.contact_cutoff     = 5.0
params.hbond_cutoff       = 3.5
params.saltbridge_cutoff  = 4.0
params.stag_score_script  = null   // NOT SUPPLIED: a scorer taking the ranked PDBs
params.stag_probabilities = null   // or supply STAG-LLM probabilities directly

params.run_plots          = true
// TCRen is the SCORING step of this arm. PyRosetta is interface QC beside pLDDT and is off
// by default: its interface dG in REU scales with interface size, so it tracks BSA and
// discriminates cognate from non-cognate pairs weakly, which is not what this arm asks.
params.run_tcren          = true
params.tcren_potential    = null     // REQUIRED with --run_tcren: pin the matrix, no default
params.tcren_cache        = null     // writable cache; TCRen fetches assets on first use
params.tcren_peptides     = null     // candidate peptide list to rank against each template
params.run_pyrosetta      = false    // optional interface QC; needs a PyRosetta licence
params.outdir             = 'results_module4'
params.dry_run            = false  // resolve + validate every triple, call no external tool

// script names (params so they can be corrected without touching processes)
params.nettcr_script       = 'm4_nettcr_predict.py'
params.pmtnet_script       = 'm4_pmtnet_predict.py'
params.consolidate_script  = 'm4_consolidate_seq.py'
params.concordance_script  = 'module_4_concordance.py'
params.diagnostics_script  = 'module_4_control_diagnostics.py'
params.seq_to_raw_script   = 'm4_seq_to_raw.py'
params.cat_shards_script   = 'm4_cat_shards.py'
params.pmtnet_shap_script  = 'pmtnet_shap.py'
params.samplesheet_script  = 'm4_build_samplesheet.py'
params.stitchr_script      = 'm4_stitchr_fill.py'
params.resolve_mhc_script  = 'm4_resolve_mhc.py'
params.tcrmodel2_script    = 'run_tcrmodel2.py'
params.tcrmodel2_ub_pmhc_script = 'run_tcrmodel2_ub_pmhc.py'
params.tcrmodel2_ub_tcr_script  = 'run_tcrmodel2_ub_tcr.py'
params.relax_score_script  = 'm4_relax_score.py'
params.evidence_plots_script = 'm4_evidence_plots.py'
params.select_controls_script = 'm4_select_controls.py'
params.tcren_script        = 'm4_tcren_score.py'
params.contacts_script     = 'interface_hydrophobicity.py'
params.stag_logit_script   = 'm4_stag_logit.py'
params.collect_script      = 'm4_collect.py'
params.interface_plots_script = 'm4_interface_plots.py'

// ---------------------------------------------------------------------------- progress bar
def renderBar(int n, int total) {
    int w = 30
    int f   = ((w * n) / total + 0.5) as int
    int pct = ((100 * n) / total + 0.5) as int
    return "${pct}%|" + ('█' * f) + ('░' * (w - f)) + "| ${n}/${total}"
}
def stageBar(int n, int total, String label, String detail) {
    println ''
    println "  ${label}"
    println "  ${renderBar(n, total)}"
    if (detail?.trim()) println "  ↳ ${detail}"
}

// turn a samplesheet row into the meta map every downstream process threads
def metaOf(row) {
    [
        id      : row.id,
        tcr_id  : row.tcr_id  ?: row.id,
        cdr3a   : row.cdr3a   ?: '',
        cdr3b   : row.cdr3b   ?: '',
        peptide : row.peptide,
        allele  : row.allele,
        label   : row.label   ?: '',
        tcra_seq: row.tcra_seq,
        tcrb_seq: row.tcrb_seq,
        mhca_seq: row.mhca_seq,
        mhcb_seq: row.mhcb_seq ?: '',
        hla_class: (row.mhcb_seq ? 2 : 1),
    ]
}

// ============================================================================ processes

// ---------------------------------------------------------------- sequence arm
// The deck (slides 11 and 18) runs this arm FIRST and selects the complexes the
// structure arm models from it. NetTCR-2.2 and pMTnet are independent of each other,
// so Nextflow runs them in parallel and CONSOLIDATE_SEQ joins them.

process PREDICT_NETTCR {
    tag "nettcr"
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: 'nettcr_predictions.tsv'
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: '*.summary'
    input:
    path pairs
    path repo,  stageAs: 'nettcr_repo'
    path cdr12, stageAs: 'cdr12_table'
    output:
    path "nettcr_predictions.tsv", emit: predictions
    path "nettcr.summary",         emit: sm
    shell:
    '''
    set -euo pipefail
    REPO="";  [ -d "!{repo}" ]  && REPO="--repo $(readlink -f "!{repo}")"
    CDR12=""; [ -s "!{cdr12}" ] && CDR12="--cdr12-table !{cdr12}"
    python3 "$(command -v !{params.nettcr_script})" \
        --pairs "!{pairs}" \
        --out nettcr_predictions.tsv \
        --summary nettcr.summary \
        --model-type "!{params.nettcr_model_type}" \
        $REPO $CDR12 --extra "!{params.nettcr_extra}"
    '''
    stub:
    """
    printf 'tcr_id\\tpeptide\\tallele\\tcdr3a\\tcdr3b\\tnettcr_score\\n' > nettcr_predictions.tsv
    printf 'TCR1\\tMTFPATWTGAK\\tA*11:01\\tCAGEDSGAGSYQLTF\\tCASSPPSTDTQYF\\t0.8120\\n' >> nettcr_predictions.tsv
    printf 'TCR1\\tHLLQVGLRWQR\\tA*11:01\\tCAGEDSGAGSYQLTF\\tCASSPPSTDTQYF\\t0.1340\\n' >> nettcr_predictions.tsv
    printf 'TCR1\\tGILGFVFTL\\tA*02:01\\tCAGEDSGAGSYQLTF\\tCASSPPSTDTQYF\\t0.4410\\n' >> nettcr_predictions.tsv
    echo "NetTCR-2.2 [script=${params.nettcr_script}]: 3 rows" > nettcr.summary
    """
}

process PREDICT_PMTNET {
    tag "pmtnet"
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: 'pmtnet_predictions.tsv'
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: '*.summary'
    input:
    path pairs
    path repo, stageAs: 'pmtnet_repo'
    path lib,  stageAs: 'pmtnet_library'
    output:
    path "pmtnet_predictions.tsv", emit: predictions
    path "pmtnet.summary",         emit: sm
    shell:
    '''
    set -euo pipefail
    REPO=""; [ -d "!{repo}" ] && REPO="--repo $(readlink -f "!{repo}")"
    LIB="";  [ -d "!{lib}" ]  && LIB="--library $(readlink -f "!{lib}")"
    python3 "$(command -v !{params.pmtnet_script})" \
        --pairs "!{pairs}" \
        --out pmtnet_predictions.tsv \
        --summary pmtnet.summary \
        $REPO $LIB --extra "!{params.pmtnet_extra}"
    '''
    stub:
    """
    printf 'tcr_id\\tpeptide\\tallele\\tcdr3b\\tpmtnet_rank\\tpmtnet_score\\n' > pmtnet_predictions.tsv
    printf 'TCR1\\tMTFPATWTGAK\\tA*11:01\\tCASSPPSTDTQYF\\t0.0210\\t-0.0210\\n' >> pmtnet_predictions.tsv
    printf 'TCR1\\tHLLQVGLRWQR\\tA*11:01\\tCASSPPSTDTQYF\\t0.7740\\t-0.7740\\n' >> pmtnet_predictions.tsv
    printf 'TCR1\\tGILGFVFTL\\tA*02:01\\tCASSPPSTDTQYF\\t0.3050\\t-0.3050\\n' >> pmtnet_predictions.tsv
    echo "pMTnet [script=${params.pmtnet_script}]: 3 rows" > pmtnet.summary
    """
}

process CONSOLIDATE_SEQ {
    tag "consolidate"
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: 'seq_consolidated.tsv'
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: '*.summary'
    input:
    path nettcr, stageAs: 'nettcr_in/*'
    path pmtnet, stageAs: 'pmtnet_in/*'
    path controls, stageAs: 'controls_in'
    output:
    path "seq_consolidated.tsv", emit: consolidated
    path "consolidate.summary",  emit: sm
    shell:
    '''
    set -euo pipefail
    NT=""; ls nettcr_in/* >/dev/null 2>&1 && NT="--nettcr $(ls nettcr_in/*)"
    PM=""; ls pmtnet_in/* >/dev/null 2>&1 && PM="--pmtnet $(ls pmtnet_in/*)"
    CT=""; [ -s "!{controls}" ] && CT="--controls !{controls}"
    python3 "$(command -v !{params.consolidate_script})" \
        $NT $PM $CT \
        --out seq_consolidated.tsv \
        --summary consolidate.summary \
        --min-peptides !{params.min_peptides} \
        --high !{params.pct_high} --low !{params.pct_low}
    '''
    stub:
    """
    printf 'pair_id\\ttcr_id\\tpeptide\\tallele\\tnettcr_score\\tnettcr_percentile\\tpmtnet_rank\\tpmtnet_score\\tpmtnet_percentile\\tseq_percentile_mean\\tseq_percentile_delta\\tseq_call\\tseq_percentile_reliable\\n' > seq_consolidated.tsv
    printf 'TCR1|MTFPATWTGAK\\tTCR1\\tMTFPATWTGAK\\tA*11:01\\t0.8120\\t100.0\\t0.0210\\t-0.0210\\t100.0\\t100.0\\t0.0\\tboth_high\\t1\\n' >> seq_consolidated.tsv
    printf 'TCR1|GILGFVFTL\\tTCR1\\tGILGFVFTL\\tA*02:01\\t0.4410\\t66.7\\t0.3050\\t-0.3050\\t66.7\\t66.7\\t0.0\\tmiddle\\t1\\n' >> seq_consolidated.tsv
    printf 'TCR1|HLLQVGLRWQR\\tTCR1\\tHLLQVGLRWQR\\tA*11:01\\t0.1340\\t33.3\\t0.7740\\t-0.7740\\t33.3\\t33.3\\t0.0\\tboth_low\\t1\\n' >> seq_consolidated.tsv
    echo "Consolidation [script=${params.consolidate_script}]: 3 rows" > consolidate.summary
    """
}

process SEQ_CONCORDANCE {
    tag "concordance"
    publishDir "${params.outdir}/sequence/concordance", mode: 'copy', pattern: 'concordance_out/*'
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: '*.summary'
    input:
    path nettcr, stageAs: 'nettcr_in/*'
    path pmtnet, stageAs: 'pmtnet_in/*'
    path controls, stageAs: 'controls_in'
    output:
    path "concordance_out/*",   emit: out
    path "concordance.summary", emit: sm
    shell:
    '''
    set -euo pipefail
    # the script takes one file per predictor; the arm may emit several shards
    python3 "$(command -v !{params.cat_shards_script})" \
        nettcr_in nettcr_all.tsv  pmtnet_in pmtnet_all.tsv

    # module_4_concordance.py is vendored UNMODIFIED and reads the PREDICTORS' OWN output
    # shapes (peptide,A3,B3,prediction and CDR3,Antigen,HLA,Rank), so the arm's normalised
    # tables are renamed into those shapes first. Renaming only -- no score is recomputed.
    python3 "$(command -v !{params.seq_to_raw_script})" \
        --nettcr nettcr_all.tsv --nettcr-out nettcr_raw.csv \
        --pmtnet pmtnet_all.tsv --pmtnet-out pmtnet_raw.csv

    # its --controls is a COGNATE list, not a labelled one: every row there is taken as a
    # positive, so handing it the labelled file would mark the labelled NEGATIVES cognate
    # and invert the intra-tool analysis. The labelled file is projected to its positives.
    CTL=""
    if [ -s "!{controls}" ]; then
        python3 "$(command -v !{params.seq_to_raw_script})" \
            --controls "!{controls}" --cognate-out cognate_controls.csv
        CTL="--controls cognate_controls.csv"
    fi
    EXP=""
    if [ -n "!{params.expected_hla ?: ''}" ]; then
        EXP="--expected-hla $(printf '%s' "!{params.expected_hla ?: ''}" | tr ',' ' ')"
    fi

    mkdir -p concordance_out
    python3 "$(command -v !{params.concordance_script})" \
        --nettcr nettcr_raw.csv \
        --pmtnet pmtnet_raw.csv \
        --outdir concordance_out \
        --collapse-hla "!{params.collapse_hla}" \
        --reactive-threshold !{params.reactive_threshold} \
        --nettcr-sim-min !{params.nettcr_sim_min} \
        --nettcr-binder-pct !{params.nettcr_binder_pct} \
        --pmtnet-binder-rank !{params.pmtnet_binder_rank} \
        $CTL $EXP | tee concordance_out/concordance_report.txt

    # the script writes no .summary of its own, so one is built from what it produced.
    # The verdict is lifted VERBATIM from its console report rather than recomputed here,
    # so the summary can never disagree with the figures beside it.
    NR=$(( $(wc -l < concordance_out/merged_harmonized.tsv) - 1 ))
    VERDICT=$(grep -m1 '^VERDICT' concordance_out/concordance_report.txt || echo "VERDICT: not reported")
    echo "Concordance [script=!{params.concordance_script}]: ${NR} harmonised row(s) | ${VERDICT}" \
        > concordance.summary
    cat concordance.summary
    '''
    stub:
    """
    mkdir -p concordance_out
    printf 'peptide\\tcdr3b_core\\tnettcr_score\\tpmtnet_rank\\tnettcr_pct\\tpmtnet_pct\\tcombined_pct\\tcontrol\\tis_cognate\\n' > concordance_out/merged_harmonized.tsv
    printf 'MTFPATWTGAK\\tASSPPSTDTQY\\t0.8120\\t0.0210\\t1.0\\t1.0\\t1.0\\tpc\\tTrue\\n' >> concordance_out/merged_harmonized.tsv
    printf 'cdr3b_core\\ttool\\tpeptide\\tn_peptides\\tcognate_pct\\tcognate_rank\\tper_tcr_auc\\tn_neg\\n' > concordance_out/intra_tool_summary.tsv
    printf 'ASSPPSTDTQY\\tNetTCR2.2\\tMTFPATWTGAK\\t3\\t1.0\\t1\\t1.0\\t2\\n' >> concordance_out/intra_tool_summary.tsv
    printf 'cdr3b_core\\tn\\tspearman\\tcognate_reactive_both\\tcognate_nettcr_only\\tcognate_pmtnet_only\\tcognate_neither\\n' > concordance_out/inter_tool_summary.tsv
    printf 'ASSPPSTDTQY\\t3\\t1.0\\t1\\t0\\t0\\t0\\n' >> concordance_out/inter_tool_summary.tsv
    cp concordance_out/merged_harmonized.tsv concordance_out/concordance_eligible_subset.tsv
    printf 'VERDICT on 3 jointly-scorable pairs: ranking very strong, Spearman=1.00.\\n' > concordance_out/concordance_report.txt
    for f in concordance_heatmap reactive_venn per_tcr_rank_dotplot; do
      printf '\\211PNG\\r\\n\\032\\n' > concordance_out/\${f}.png
    done
    printf 'Concordance [script=${params.concordance_script}]: 1 harmonised row(s) | VERDICT on 3 jointly-scorable pairs: ranking very strong, Spearman=1.00.\\n' > concordance.summary
    """
}

process CONTROL_DIAGNOSTICS {
    tag "control diagnostics"
    publishDir "${params.outdir}/sequence/control_diagnostics", mode: 'copy', pattern: 'diag_out/*'
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: '*.summary'
    input:
    path nettcr, stageAs: 'nettcr_in/*'
    path pmtnet, stageAs: 'pmtnet_in/*'
    path controls
    output:
    path "diag_out/*",                  emit: out
    path "control_diagnostics.summary", emit: sm
    shell:
    '''
    set -euo pipefail
    python3 "$(command -v !{params.cat_shards_script})" \
        nettcr_in nettcr_all.tsv  pmtnet_in pmtnet_all.tsv
    python3 "$(command -v !{params.seq_to_raw_script})" \
        --nettcr nettcr_all.tsv --nettcr-out nettcr_raw.csv \
        --pmtnet pmtnet_all.tsv --pmtnet-out pmtnet_raw.csv

    mkdir -p diag_out
    # this script takes the LABELLED controls as they are (cdr3b, peptide, label, and
    # optionally tcr_id, hla, panel) -- no projection, unlike the concordance step. It
    # splits TCRs into one figure per panel, so give each TCR a single panel/HLA value.
    python3 "$(command -v !{params.diagnostics_script})" \
        --nettcr nettcr_raw.csv \
        --pmtnet pmtnet_raw.csv \
        --controls "!{controls}" \
        --outdir diag_out \
        --scale "!{params.diagnostics_scale}" \
        --boundary "!{params.diagnostics_boundary}" \
        --kappa-pred !{params.kappa_pred} | tee diag_out/control_diagnostics_report.txt

    NFIG=$(ls diag_out/*.png 2>/dev/null | wc -l)
    PANEL=$(grep -m1 '^TCRs (controls)' diag_out/control_diagnostics_report.txt || echo "panel not reported")
    echo "Control diagnostics [script=!{params.diagnostics_script}]: ${NFIG} figure(s) | ${PANEL}" \
        > control_diagnostics.summary
    cat control_diagnostics.summary
    '''
    stub:
    """
    mkdir -p diag_out
    printf 'TCRs (controls): 2 | labelled pairs: 6 (pos 2, neg 4)\\n' > diag_out/control_diagnostics_report.txt
    for f in ranking_heatmap_NetTCR22_noncanonical ranking_heatmap_pMTnet_noncanonical bayes_ridgeline_NetTCR22_noncanonical_raw bayes_ridgeline_pMTnet_noncanonical_raw bayes_ridgeline_NetTCR22_noncanonical_rank bayes_ridgeline_pMTnet_noncanonical_rank; do
      printf '\\211PNG\\r\\n\\032\\n' > diag_out/\${f}.png
    done
    printf 'Control diagnostics [script=${params.diagnostics_script}]: 6 figure(s) | TCRs (controls): 2 | labelled pairs: 6 (pos 2, neg 4)\\n' > control_diagnostics.summary
    """
}

process PMTNET_SHAP {
    tag "pmtnet explainability"
    publishDir "${params.outdir}/sequence/pmtnet_shap", mode: 'copy', pattern: 'shap_out/*'
    publishDir "${params.outdir}/sequence", mode: 'copy', pattern: '*.summary'
    input:
    path pairs
    path repo, stageAs: 'pmtnet_repo'
    path lib,  stageAs: 'pmtnet_library'
    output:
    path "shap_out/*",          emit: out
    path "pmtnet_shap.summary", emit: sm
    shell:
    '''
    set -euo pipefail
    # --mode pmtnet calls the real model once per perturbed pair, which needs the repo AND
    # the library; without both, --mode demo runs the same plumbing on a transparent
    # stand-in so the step is reproducible rather than silently absent. The mode used is
    # written into the summary, so a demo run can never be mistaken for a pMTnet run.
    MODE="!{params.shap_mode ?: ''}"
    if [ -z "${MODE}" ]; then
        if [ -d "!{repo}" ] && [ -d "!{lib}" ]; then MODE=pmtnet; else MODE=demo; fi
    fi
    if [ "${MODE}" = "pmtnet" ] && { [ ! -d "!{repo}" ] || [ ! -d "!{lib}" ]; }; then
        echo "--shap_mode pmtnet needs both --pmtnet_repo and --pmtnet_library" >&2
        exit 1
    fi
    if [ "${MODE}" = "pmtnet" ]; then
        R=$(readlink -f "!{repo}"); L=$(readlink -f "!{lib}")
        python3 "$(command -v !{params.pmtnet_shap_script})" \
            --pairs "!{pairs}" --mode pmtnet --method "!{params.shap_method}" \
            --nsamples !{params.shap_nsamples} --split-regions \
            --pmtnet-cmd "python3 ${R}/pMTnet.py -input {input} -library ${L} -output {outdir} -output_log {outdir}/pmtnet.log" \
            --pmtnet-out prediction.csv --rank-col Rank \
            --outdir shap_out
    else
        python3 "$(command -v !{params.pmtnet_shap_script})" \
            --pairs "!{pairs}" --mode demo --method "!{params.shap_method}" \
            --nsamples !{params.shap_nsamples} --split-regions \
            --outdir shap_out
    fi
    NR=$(( $(wc -l < shap_out/pmtnet_attribution.tsv) - 1 ))
    echo "pMTnet explainability [script=!{params.pmtnet_shap_script}]: ${NR} attribution row(s), mode=${MODE}, method=!{params.shap_method}" \
        | tee pmtnet_shap.summary
    '''
    stub:
    """
    mkdir -p shap_out
    printf 'cdr3b\\tpeptide\\thla\\tregion\\tposition\\tresidue\\tattribution\\n' > shap_out/pmtnet_attribution.tsv
    printf 'CASSPPSTDTQYF\\tMTFPATWTGAK\\tA*11:01\\tCDR3b\\t1\\tC\\t0.1240\\n' >> shap_out/pmtnet_attribution.tsv
    printf '\\211PNG\\r\\n\\032\\n' > shap_out/CASSPPSTDTQYF__MTFPATWTGAK__A1101.png
    echo "pMTnet explainability [script=${params.pmtnet_shap_script}]: 1 attribution row(s), mode=demo, method=${params.shap_method}" > pmtnet_shap.summary
    """
}

process BUILD_SAMPLESHEET {
    tag "samplesheet"
    publishDir "${params.outdir}/samplesheet", mode: 'copy'
    input:
    path labels
    path master
    path tcr_db
    path allele_map
    output:
    path 'pairs.csv',             emit: pairs
    path 'samplesheet.summary',   emit: sm
    shell:
    '''
    set -euo pipefail
    MASTER=""; [ "!{master}"     != "NO_MASTER"     ] && MASTER="--master !{master}"
    TCRDB="";  [ "!{tcr_db}"     != "NO_TCR_DB"     ] && TCRDB="--tcr-db !{tcr_db}"
    AMAP="";   [ "!{allele_map}" != "NO_ALLELE_MAP" ] && AMAP="--allele-map !{allele_map}"
    ALLELE=""; [ -n "!{params.allele ?: ''}" ] && ALLELE="--allele !{params.allele ?: ''}"
    python3 "$(command -v !{params.samplesheet_script})" \
        --labels "!{labels}" $MASTER $TCRDB $AMAP $ALLELE --out pairs.csv
    NR=$(( $(wc -l < pairs.csv) - 1 ))
    echo "Samplesheet [script=!{params.samplesheet_script}]: ${NR} clonotype x peptide pair(s)" \
        | tee samplesheet.summary
    '''
    stub:
    """
    printf 'id,tcr_id,cdr3a,cdr3b,trav,traj,trbv,trbj,tcra_seq,tcrb_seq,peptide,allele,mhca_seq,mhcb_seq,label\\n' > pairs.csv
    printf 'test_pep_1,tcr1,CAGEDSGAGSYQLTF,CASSPPSTDTQYF,,,,,GQQVMQIPQ,NAGVTQTPK,MTFPATWTGAK,A*11:01,GSHSMRYFY,,positive\\n' >> pairs.csv
    echo "Samplesheet [script=${params.samplesheet_script}]: 1 clonotype x peptide pair(s)" > samplesheet.summary
    """
}

process STITCHR {
    tag "stitchr"
    publishDir "${params.outdir}/samplesheet", mode: 'copy'
    input:
    path pairs
    output:
    path 'stitched_pairs.csv', emit: pairs
    path 'stitchr.summary',    emit: sm
    shell:
    '''
    set -euo pipefail
    # stitchrdl must have been run once to fetch the IMGT data; this does not fetch.
    python3 "$(command -v !{params.stitchr_script})" \
        --pairs "!{pairs}" --species "!{params.stitchr_species}" --out stitched_pairs.csv
    NF=$(grep -c . stitched_pairs.csv || true)
    echo "STITCHR [script=!{params.stitchr_script}]: $(( NF - 1 )) row(s), V/J/CDR3 -> full TCRa/b" \
        | tee stitchr.summary
    '''
    stub:
    """
    cp ${pairs} stitched_pairs.csv
    echo "STITCHR [script=${params.stitchr_script}]: \$(( \$(wc -l < stitched_pairs.csv) - 1 )) row(s), V/J/CDR3 -> full TCRa/b" > stitchr.summary
    """
}

process RESOLVE_MHC {
    tag "resolve_mhc"
    publishDir "${params.outdir}/samplesheet", mode: 'copy'
    input:
    path pairs
    path mhc_table
    output:
    path 'resolved_pairs.csv', emit: pairs
    path 'resolve_mhc.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    python3 "$(command -v !{params.resolve_mhc_script})" \
        --pairs "!{pairs}" --mhc-table "!{mhc_table}" --out resolved_pairs.csv
    NR=$(( $(wc -l < resolved_pairs.csv) - 1 ))
    echo "RESOLVE_MHC [script=!{params.resolve_mhc_script}]: ${NR} row(s) resolved against !{mhc_table}" \
        | tee resolve_mhc.summary
    '''
    stub:
    """
    cp ${pairs} resolved_pairs.csv
    echo "RESOLVE_MHC [script=${params.resolve_mhc_script}]: \$(( \$(wc -l < resolved_pairs.csv) - 1 )) row(s) resolved against ${mhc_table}" > resolved_pairs.summary
    mv resolved_pairs.summary resolve_mhc.summary
    """
}

process MODEL_TCRMODEL2 {
    tag "${meta.id}"
    label 'gpu'
    // the driver writes <job_id>/ranked_*.pdb, so the pattern has to carry that directory
    publishDir "${params.outdir}/structures", mode: 'copy', pattern: '*/ranked_*.pdb'
    publishDir "${params.outdir}/structures", mode: 'copy', pattern: '*_statistics.json'
    publishDir "${params.outdir}/structures", mode: 'copy', pattern: '*/dry_run.txt'
    publishDir "${params.outdir}/structures", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), val(row)
    path ori_db, stageAs: 'ori_db'
    path tp_db,  stageAs: 'tp_db'
    path tcrmodel2_scripts, stageAs: 'tcrmodel2_scripts'
    path tcrmodel2_data,    stageAs: 'tcrmodel2_data'
    output:
    tuple val(meta), path("${meta.id}/ranked_0.pdb"),         emit: top
    tuple val(meta), path("${meta.id}/ranked_*.pdb"),         emit: models
    tuple val(meta), path("${meta.id}_statistics.json"),      emit: stats
    path "${meta.id}_statistics.json",                        emit: stats_only
    path "${meta.id}/dry_run.txt",                            emit: dryrun, optional: true
    path "${meta.id}.summary",                                emit: sm
    shell:
    '''
    set -euo pipefail
    # The driver does `from scripts import parse_tcr_seq, pdb_utils, pmhc_templates,
    # seq_utils, tcr_utils`, and those five modules ARE vendored at bin/scripts/. Python
    # puts the script's own directory on sys.path, so running bin/run_tcrmodel2.py makes
    # bin/scripts importable with no PYTHONPATH at all. The copy below is only so that
    # anything else resolving `scripts/` relative to the working directory -- notably
    # seq_utils.trim_mhc, which opens "./scripts/mhc_hmm/classI.hmm" -- finds it too.
    BINDIR=$(dirname "$(command -v !{params.tcrmodel2_script})")
    mkdir -p scripts
    cp -R "${BINDIR}/scripts/." scripts/ 2>/dev/null || true
    # --tcrmodel2_scripts overlays whatever the vendored copy lacks: the mhc_hmm/ profiles
    # are binary HMMs and were not part of the supplied .py/.sh set, so trimming an
    # over-long MHC sequence still needs them. Existing files are NOT overwritten.
    if [ -d "!{tcrmodel2_scripts}" ]; then
        cp -R -n "!{tcrmodel2_scripts}/." scripts/ 2>/dev/null || true
    fi
    # pmhc_templates.py and parse_tcr_seq.py read data/templates and data/databases by a
    # path relative to the working directory, so the TCRmodel2 data tree is linked in as
    # ./data rather than passed as a flag -- those paths are not parameterised upstream.
    if [ -d "!{tcrmodel2_data}" ]; then
        ln -sfn "$(readlink -f "!{tcrmodel2_data}")" data
    fi
    # run_alphafold_tcrmodel2.3.py is invoked by bare relative name from the driver
    ln -sfn "${BINDIR}/run_alphafold_tcrmodel2.3.py" run_alphafold_tcrmodel2.3.py
    export TF_FORCE_GPU_ALLOW_GROWTH=true   # as run_tcrmodel.sh set it

    MHCB=""; [ -n "!{meta.mhcb_seq}" ] && MHCB="--mhcb_seq=!{meta.mhcb_seq}"
    IGN="";  [ -n "!{params.ignore_pdbs ?: ''}" ] && IGN="--ignore_pdbs_string=!{params.ignore_pdbs ?: ''}"

    echo "[model] TCRmodel2 !{meta.id}: !{meta.peptide} / !{meta.allele} (class !{meta.hla_class})"
    mkdir -p "!{meta.id}"

    if [ "!{params.dry_run}" = "true" ]; then
        # resolve and record every input without invoking AlphaFold
        PEP_LEN=$(printf '%s' "!{meta.peptide}"  | wc -c)
        TCRA_LEN=$(printf '%s' "!{meta.tcra_seq}" | wc -c)
        TCRB_LEN=$(printf '%s' "!{meta.tcrb_seq}" | wc -c)
        MHCA_LEN=$(printf '%s' "!{meta.mhca_seq}" | wc -c)
        {
          echo "job_id=!{meta.id}"
          echo "peptide=!{meta.peptide} peptide_len=${PEP_LEN}"
          echo "allele=!{meta.allele} hla_class=!{meta.hla_class}"
          echo "tcra_len=${TCRA_LEN} tcrb_len=${TCRB_LEN} mhca_len=${MHCA_LEN}"
          echo "cdr3a=!{meta.cdr3a} cdr3b=!{meta.cdr3b}"
          echo "script=!{params.tcrmodel2_script}"
          echo "scripts_pkg=$(ls scripts/*.py 2>/dev/null | wc -l) module(s) vendored"
          echo "mhc_hmm=$([ -d scripts/mhc_hmm ] && echo present || echo MISSING)"
          echo "data_tree=$([ -d data/templates ] && echo present || echo MISSING)"
        } > "!{meta.id}/dry_run.txt"
        # class I peptides must be 8-15 aa and class II exactly 11; the driver exits on
        # a violation, so a dry run is the cheap place to find it
        if [ "!{meta.hla_class}" = "1" ] && { [ "${PEP_LEN}" -lt 8 ] || [ "${PEP_LEN}" -gt 15 ]; }; then
            echo "[!{meta.id}] peptide !{meta.peptide} is ${PEP_LEN} aa; class I TCRmodel2 needs 8-15" >&2
            exit 1
        fi
        if [ "!{meta.hla_class}" = "2" ] && [ "${PEP_LEN}" -ne 11 ]; then
            echo "[!{meta.id}] peptide !{meta.peptide} is ${PEP_LEN} aa; class II TCRmodel2 needs exactly 11 (9 aa core + 1 each side)" >&2
            exit 1
        fi
        if [ -z "!{meta.tcra_seq}" ] || [ -z "!{meta.tcrb_seq}" ] || [ -z "!{meta.mhca_seq}" ]; then
            echo "[!{meta.id}] missing a required sequence (tcra/tcrb/mhca)" >&2
            exit 1
        fi
        : > "!{meta.id}/ranked_0.pdb"
        echo '{"ranked_0": {}}' > "!{meta.id}_statistics.json"
        echo "DRY_RUN TCRmodel2 [script=!{params.tcrmodel2_script}] (!{meta.id})" | tee "!{meta.id}.summary"
        exit 0
    fi

    python3 "$(command -v !{params.tcrmodel2_script})" \
        --job_id="!{meta.id}" \
        --output_dir=. \
        --tcra_seq="!{meta.tcra_seq}" \
        --tcrb_seq="!{meta.tcrb_seq}" \
        --pep_seq="!{meta.peptide}" \
        --mhca_seq="!{meta.mhca_seq}" \
        $MHCB $IGN \
        --max_template_date="!{params.max_template_date}" \
        --relax_structures=!{params.relax_structures} \
        --tp_db="!{tp_db}" \
        --ori_db="!{ori_db}"

    # the driver writes <output_dir>/<job_id>/statistics.json; give it a unique name so a
    # collect step can stage every complex's statistics side by side
    cp "!{meta.id}/statistics.json" "!{meta.id}_statistics.json"
    NM=$(ls "!{meta.id}"/ranked_*.pdb 2>/dev/null | wc -l)
    PL=$(python3 -c "import json,sys; d=json.load(open('!{meta.id}_statistics.json')); print(d.get('ranked_0',{}).get('plddt','NA'))")
    echo "TCRmodel2 [script=!{params.tcrmodel2_script}]: !{meta.id} ${NM} model(s), ranked_0 pLDDT=${PL}" \
        | tee "!{meta.id}.summary"
    '''
    stub:
    """
    mkdir -p ${meta.id}
    for r in 0 1 2 3 4; do
      printf 'ATOM      1  CA  GLY A   1      11.104   6.134  -6.504  1.00 85.00           C\\n' > ${meta.id}/ranked_\${r}.pdb
      printf 'ATOM      2  CA  ALA C   1      13.104   8.134  -4.504  1.00 80.00           C\\n' >> ${meta.id}/ranked_\${r}.pdb
      printf 'ATOM      3  CA  SER D   1      15.104  10.134  -2.504  1.00 75.00           C\\n' >> ${meta.id}/ranked_\${r}.pdb
      printf 'ATOM      4  CA  LEU E   1      17.104  12.134  -0.504  1.00 70.00           C\\n' >> ${meta.id}/ranked_\${r}.pdb
      printf 'END\\n' >> ${meta.id}/ranked_\${r}.pdb
    done
    cat > ${meta.id}_statistics.json <<'JSON'
{
    "ranked_0": {"ranking_confidence": 0.81, "plddt": 85.4, "ptm": 0.74, "iptm": 0.82,
                 "tcr-pmhc_iptm": 0.66, "cdr3a_plddt": 78.1, "cdr3b_plddt": 80.3, "IpLDDT": "76.20"},
    "ranked_1": {"ranking_confidence": 0.78, "plddt": 83.1, "ptm": 0.72, "iptm": 0.79,
                 "tcr-pmhc_iptm": 0.61, "cdr3a_plddt": 75.0, "cdr3b_plddt": 77.9, "IpLDDT": "74.10"},
    "pmhc_tmplts": ["5d2n_A"], "tcra_tmplts": ["4jrx_D"], "tcrb_tmplts": ["4jrx_E"]
}
JSON
    cp ${meta.id}_statistics.json ${meta.id}/statistics.json
    echo "TCRmodel2 [script=${params.tcrmodel2_script}]: ${meta.id} 5 model(s), ranked_0 pLDDT=85.4" > ${meta.id}.summary
    """
}

process MODEL_UB_PMHC {
    tag "${meta.id}"
    label 'gpu'
    publishDir "${params.outdir}/unbound_pmhc", mode: 'copy', pattern: 'ub_pmhc_*'
    publishDir "${params.outdir}/unbound_pmhc", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), val(row)
    path ori_db, stageAs: 'ori_db'
    path tp_db,  stageAs: 'tp_db'
    path tcrmodel2_scripts, stageAs: 'tcrmodel2_scripts'
    path tcrmodel2_data,    stageAs: 'tcrmodel2_data'
    output:
    tuple val(meta), path("ub_pmhc_${meta.id}"), emit: structures
    path "${meta.id}_ub_pmhc.summary",            emit: sm
    shell:
    '''
    set -euo pipefail
    # the vendored TCRmodel2 scripts/ package, the mhc_hmm overlay and the data tree:
    # see MODEL_TCRMODEL2 for why each is staged this way
    BINDIR=$(dirname "$(command -v !{params.tcrmodel2_ub_pmhc_script})")
    mkdir -p scripts
    cp -R "${BINDIR}/scripts/." scripts/ 2>/dev/null || true
    if [ -d "!{tcrmodel2_scripts}" ]; then
        cp -R -n "!{tcrmodel2_scripts}/." scripts/ 2>/dev/null || true
    fi
    if [ -d "!{tcrmodel2_data}" ]; then
        ln -sfn "$(readlink -f "!{tcrmodel2_data}")" data
    fi
    ln -sfn "${BINDIR}/run_alphafold_tcrmodel2.3.py" run_alphafold_tcrmodel2.3.py
    export TF_FORCE_GPU_ALLOW_GROWTH=true
    MHCB=""; [ -n "!{meta.mhcb_seq}" ] && MHCB="--mhcb_seq=!{meta.mhcb_seq}"
    python3 "$(command -v !{params.tcrmodel2_ub_pmhc_script})" \
        --job_id="ub_pmhc_!{meta.id}" --output_dir=. \
        --pep_seq="!{meta.peptide}" --mhca_seq="!{meta.mhca_seq}" $MHCB \
        --max_template_date="!{params.max_template_date}" \
        --tp_db="!{tp_db}" --ori_db="!{ori_db}"
    NM=$(ls "ub_pmhc_!{meta.id}"/ranked_*.pdb 2>/dev/null | wc -l)
    echo "Unbound pMHC [script=!{params.tcrmodel2_ub_pmhc_script}]: !{meta.id} ${NM} model(s)" \
        | tee "!{meta.id}_ub_pmhc.summary"
    '''
    stub:
    """
    mkdir -p ub_pmhc_${meta.id}
    : > ub_pmhc_${meta.id}/ranked_0.pdb
    echo '{"ranked_0": {"plddt": 88.0}}' > ub_pmhc_${meta.id}/statistics.json
    echo "Unbound pMHC [script=${params.tcrmodel2_ub_pmhc_script}]: ${meta.id} 1 model(s)" > ${meta.id}_ub_pmhc.summary
    """
}

process MODEL_UB_TCR {
    tag "${meta.id}"
    label 'gpu'
    publishDir "${params.outdir}/unbound_tcr", mode: 'copy', pattern: 'ub_tcr_*'
    publishDir "${params.outdir}/unbound_tcr", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), val(row)
    path ori_db, stageAs: 'ori_db'
    path tp_db,  stageAs: 'tp_db'
    path tcrmodel2_scripts, stageAs: 'tcrmodel2_scripts'
    path tcrmodel2_data,    stageAs: 'tcrmodel2_data'
    output:
    tuple val(meta), path("ub_tcr_${meta.id}"), emit: structures
    path "${meta.id}_ub_tcr.summary",            emit: sm
    shell:
    '''
    set -euo pipefail
    # the vendored TCRmodel2 scripts/ package, the mhc_hmm overlay and the data tree:
    # see MODEL_TCRMODEL2 for why each is staged this way
    BINDIR=$(dirname "$(command -v !{params.tcrmodel2_ub_tcr_script})")
    mkdir -p scripts
    cp -R "${BINDIR}/scripts/." scripts/ 2>/dev/null || true
    if [ -d "!{tcrmodel2_scripts}" ]; then
        cp -R -n "!{tcrmodel2_scripts}/." scripts/ 2>/dev/null || true
    fi
    if [ -d "!{tcrmodel2_data}" ]; then
        ln -sfn "$(readlink -f "!{tcrmodel2_data}")" data
    fi
    ln -sfn "${BINDIR}/run_alphafold_tcrmodel2.3.py" run_alphafold_tcrmodel2.3.py
    export TF_FORCE_GPU_ALLOW_GROWTH=true
    python3 "$(command -v !{params.tcrmodel2_ub_tcr_script})" \
        --job_id="ub_tcr_!{meta.id}" --output_dir=. \
        --tcra_seq="!{meta.tcra_seq}" --tcrb_seq="!{meta.tcrb_seq}" \
        --max_template_date="!{params.max_template_date}" \
        --tp_db="!{tp_db}" --ori_db="!{ori_db}"
    NM=$(ls "ub_tcr_!{meta.id}"/ranked_*.pdb 2>/dev/null | wc -l)
    echo "Unbound TCR [script=!{params.tcrmodel2_ub_tcr_script}]: !{meta.id} ${NM} model(s)" \
        | tee "!{meta.id}_ub_tcr.summary"
    '''
    stub:
    """
    mkdir -p ub_tcr_${meta.id}
    : > ub_tcr_${meta.id}/ranked_0.pdb
    echo '{"ranked_0": {"plddt": 91.0}}' > ub_tcr_${meta.id}/statistics.json
    echo "Unbound TCR [script=${params.tcrmodel2_ub_tcr_script}]: ${meta.id} 1 model(s)" > ${meta.id}_ub_tcr.summary
    """
}

process SCORE_TCREN {
    tag "${meta.id}"
    publishDir "${params.outdir}/tcren", mode: 'copy', pattern: '*_tcren_*.tsv'
    publishDir "${params.outdir}/tcren", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), path(pdb)
    path peptides
    output:
    tuple val(meta), path("${meta.id}_tcren_summary.tsv"), emit: metrics
    path "${meta.id}_tcren_summary.tsv",                   emit: metrics_only
    path "${meta.id}_tcren_contacts.tsv",                  emit: contacts, optional: true
    path "${meta.id}_tcren.summary",                       emit: sm
    shell:
    '''
    set -euo pipefail
    # TCRen is this arm's scoring step. Its output is a statistical-potential ranking score,
    # NOT a ddG: a ddG is the effect of a mutation, which nothing in this module computes.
    CACHE=""; [ -n "!{params.tcren_cache ?: ''}" ] && CACHE="--cache-dir !{params.tcren_cache ?: ''}"
    PEPS="";  [ "!{peptides}" != "NO_TCREN_PEPTIDES" ] && PEPS="--peptides !{peptides}"
    python3 "$(command -v !{params.tcren_script})" \
        --pdb "!{pdb}" --id "!{meta.id}" \
        --potential "!{params.tcren_potential}" \
        --mhc-chains !{params.mhc_chains} \
        --peptide-chains !{params.peptide_chains} \
        --tcr-chains !{params.tcr_chains} \
        $CACHE $PEPS \
        --out "!{meta.id}_tcren_summary.tsv" \
        --contacts-out "!{meta.id}_tcren_contacts.tsv"
    SC=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $(h["tcren_score_sum"])}' \
            "!{meta.id}_tcren_summary.tsv" | head -1)
    echo "TCRen [script=!{params.tcren_script}]: !{meta.id} summed interface score=${SC} (potential=!{params.tcren_potential})" \
        | tee "!{meta.id}_tcren.summary"
    '''
    stub:
    """
    printf 'id\\ttcren_score_sum\\ttcren_score_mean\\ttcren_n_contacts\\ttcren_potential\\ttcren_version\\n' > ${meta.id}_tcren_summary.tsv
    printf '${meta.id}\\t-4.525513\\t-0.251417\\t18\\t${params.tcren_potential ?: "original_tcren"}\\tstub\\n' >> ${meta.id}_tcren_summary.tsv
    printf 'pmhc_chain\\tpmhc_res\\ttcr_chain\\ttcr_res\\ttcren_score\\n' > ${meta.id}_tcren_contacts.tsv
    printf 'C\\t5\\tE\\t109\\t-1.204\\nA\\t65\\tD\\t107\\t-0.318\\n' >> ${meta.id}_tcren_contacts.tsv
    echo "TCRen [script=${params.tcren_script}]: ${meta.id} summed interface score=-4.525513 (potential=${params.tcren_potential ?: "original_tcren"})" > ${meta.id}_tcren.summary
    """
}

// Optional interface QC, off by default. This asks whether the predicted complex is a
// physically sensible interface at all (packing, complementarity, buried area), which belongs
// beside pLDDT. It is NOT the arm's reactivity score -- see bin/README.txt.
process RELAX_SCORE_PYROSETTA {
    tag "${meta.id}"
    publishDir "${params.outdir}/interface_qc", mode: 'copy', pattern: '*_relaxed.pdb'
    publishDir "${params.outdir}/interface_qc", mode: 'copy', pattern: '*_interface_energetics.tsv'
    publishDir "${params.outdir}/interface_qc", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), path(pdb)
    output:
    tuple val(meta), path("${meta.id}_interface_energetics.tsv"), emit: metrics
    path "${meta.id}_interface_energetics.tsv",                   emit: metrics_only
    path "${meta.id}_relaxed.pdb",                                emit: relaxed
    path "${meta.id}_energetics.summary",                         emit: sm
    shell:
    '''
    set -euo pipefail
    echo "[energetics] FastRelax + InterfaceAnalyzer on !{meta.id} (interface !{params.interface}) ..."
    python3 "$(command -v !{params.relax_score_script})" \
        --pdb "!{pdb}" --label "!{meta.id}" --interface "!{params.interface}" \
        --relaxed-out "!{meta.id}_relaxed.pdb" \
        --out "!{meta.id}_interface_energetics.tsv"
    DG=$(awk 'NR==2{print $2}' "!{meta.id}_interface_energetics.tsv")
    echo "PyRosetta energetics [script=!{params.relax_score_script}]: !{meta.id} interface !{params.interface}, dG=${DG} REU" \
        | tee "!{meta.id}_energetics.summary"
    '''
    stub:
    """
    printf 'PDB_Name\\tInteraction_dG_(REU)\\tBSA_(A2)\\tShape_Complementarity_(Sc)\\tPackStat_Score\\n' > ${meta.id}_interface_energetics.tsv
    printf '${meta.id}\\t-32.44\\t1812.50\\t0.671\\t0.602\\n' >> ${meta.id}_interface_energetics.tsv
    : > ${meta.id}_relaxed.pdb
    echo "PyRosetta energetics [script=${params.relax_score_script}]: ${meta.id} interface ${params.interface}, dG=-32.44 REU" > ${meta.id}_energetics.summary
    """
}

process INTERFACE_CONTACTS {
    tag "${meta.id}"
    publishDir "${params.outdir}/contacts", mode: 'copy', pattern: '*_interface_*.tsv'
    publishDir "${params.outdir}/contacts", mode: 'copy', pattern: '*.png'
    publishDir "${params.outdir}/contacts", mode: 'copy', pattern: '*.pml'
    publishDir "${params.outdir}/contacts", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), path(pdb)
    output:
    tuple val(meta), path("${meta.id}_interface_metrics.tsv"), emit: metrics
    path "${meta.id}_interface_metrics.tsv",                   emit: metrics_only
    path "${meta.id}_interface_contacts.tsv",                  emit: contacts
    path "*.png",                                              emit: figures, optional: true
    path "*.pml",                                              emit: pymol,   optional: true
    path "${meta.id}_contacts.summary",                        emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    # the script names its outputs after the PDB stem, and every complex's top model is
    # called ranked_0.pdb, so stage it under the job id to keep collected names distinct
    cp "!{pdb}" "!{meta.id}.pdb"
    CDR3A=""; [ -n "!{meta.cdr3a}" ] && CDR3A="--cdr3a !{meta.cdr3a}"
    CDR3B=""; [ -n "!{meta.cdr3b}" ] && CDR3B="--cdr3b !{meta.cdr3b}"
    python3 "$(command -v !{params.contacts_script})" "!{meta.id}.pdb" \
        --mhc-chains !{params.mhc_chains} \
        --peptide-chains !{params.peptide_chains} \
        --tcr-chains !{params.tcr_chains} \
        $CDR3A $CDR3B \
        --cutoff !{params.contact_cutoff} \
        --hbond-cutoff !{params.hbond_cutoff} \
        --saltbridge-cutoff !{params.saltbridge_cutoff} \
        --label "!{meta.id}" --outdir .
    NC=$(( $(wc -l < "!{meta.id}_interface_contacts.tsv") - 1 ))
    echo "Interface contacts [script=!{params.contacts_script}]: !{meta.id} ${NC} contact(s), CDR3 x peptide submatrix" \
        | tee "!{meta.id}_contacts.summary"
    '''
    stub:
    """
    printf 'pmhc_chain\\tpmhc_res\\tpmhc_resname\\tpmhc_is_peptide\\ttcr_chain\\ttcr_res\\ttcr_resname\\ttcr_cdr3\\tmin_dist\\thbonds\\tsalt_bridges\\thydrophobic_pair\\n' > ${meta.id}_interface_contacts.tsv
    printf 'C\\t5\\tTRP\\tTrue\\tE\\t109\\tSER\\tCDR3b\\t3.41\\t1\\t0\\tFalse\\n' >> ${meta.id}_interface_contacts.tsv
    printf 'A\\t65\\tARG\\tFalse\\tD\\t107\\tGLY\\tCDR3a\\t4.12\\t0\\t1\\tFalse\\n' >> ${meta.id}_interface_contacts.tsv
    printf 'label\\tstructure\\tcontacts_total\\tcontacts_cdr3_peptide\\tpmhc_interface_residues\\ttcr_interface_residues\\tpeptide_residues_contacted\\tcdr3a_contacts_peptide\\tcdr3b_contacts_peptide\\thbonds_total\\thbonds_cdr3_peptide\\tsalt_bridges_total\\thydrophobic_contacts_total\\thydrophobic_contacts_cdr3_peptide\\tburied_sasa_total_A2\\tburied_sasa_peptide_tcr_A2\\tmean_min_dist_cdr3_peptide\\tcontacts_per_interface_residue\\n' > ${meta.id}_interface_metrics.tsv
    printf '${meta.id}\\t${meta.id}\\t2\\t1\\t2\\t2\\t1\\t1\\t1\\t1\\t1\\t1\\t0\\t0\\t1540.2\\t612.4\\t3.41\\t1.0\\n' >> ${meta.id}_interface_metrics.tsv
    : > ${meta.id}_interface_full.png
    : > ${meta.id}_cdr3_peptide.png
    : > ${meta.id}_colour_by_hydrophobicity.pml
    echo "Interface contacts [script=${params.contacts_script}]: ${meta.id} 2 contact(s), CDR3 x peptide submatrix" > ${meta.id}_contacts.summary
    """
}

process SCORE_STAG_LLM {
    tag "${meta.id}"
    publishDir "${params.outdir}/stag", mode: 'copy'
    input:
    tuple val(meta), path(models)
    path stag_script
    output:
    path "${meta.id}_stag_probabilities.tsv", emit: probabilities
    path "${meta.id}_stag.summary",           emit: sm
    shell:
    '''
    set -euo pipefail
    # The STAG-LLM scorer is NOT part of this repo: supply it with --stag_score_script.
    # Per check_contacts.sh it consumes pickled hetero-graphs built from the predicted
    # structures; the graph builder was not uploaded either, so the contract assumed here
    # is only: <script> --pdb <ranked_N.pdb>... --id <job id> --out <tsv with a
    # 'probability' column>. Adjust the script or this block to match the real one.
    python3 "$(readlink -f "!{stag_script}")" \
        --pdb !{models} --id "!{meta.id}" --out "!{meta.id}_stag_probabilities.tsv"
    NR=$(( $(wc -l < "!{meta.id}_stag_probabilities.tsv") - 1 ))
    echo "STAG-LLM [script=!{stag_script}]: !{meta.id} ${NR} ranked-model probability/probabilities" \
        | tee "!{meta.id}_stag.summary"
    '''
    stub:
    """
    printf 'id\\tranked_model\\tcontrol\\tprobability\\n' > ${meta.id}_stag_probabilities.tsv
    for r in 0 1 2 3 4; do printf '${meta.id}\\tranked_%s\\t${meta.label ?: "unknown"}\\t0.9%s\\n' "\$r" "\$r" >> ${meta.id}_stag_probabilities.tsv; done
    echo "STAG-LLM [script=${params.stag_score_script ?: 'STUB'}]: ${meta.id} 5 ranked-model probability/probabilities" > ${meta.id}_stag.summary
    """
}

process LOGIT_TABLE {
    tag "stag_logit"
    publishDir "${params.outdir}/stag", mode: 'copy'
    input:
    path probabilities
    output:
    path 'stag_logit_values_per_tcr.tsv', emit: logits
    path 'stag_logit.summary',            emit: sm
    shell:
    '''
    set -euo pipefail
    python3 "$(command -v !{params.stag_logit_script})" \
        --probabilities !{probabilities} --out stag_logit_values_per_tcr.tsv
    NR=$(( $(wc -l < stag_logit_values_per_tcr.tsv) - 1 ))
    echo "STAG logit table [script=!{params.stag_logit_script}]: ${NR} logit score(s)" \
        | tee stag_logit.summary
    '''
    stub:
    """
    printf 'Model\\tranked_model\\tControl\\tLogit score\\n' > stag_logit_values_per_tcr.tsv
    printf 'test_pep_1\\tranked_0\\tpositive\\t2.9444389791664403\\n' >> stag_logit_values_per_tcr.tsv
    echo "STAG logit table [script=${params.stag_logit_script}]: 1 logit score(s)" > stag_logit.summary
    """
}

process COLLECT_M4 {
    tag "collect"
    publishDir "${params.outdir}/evidence", mode: 'copy'
    input:
    path stats
    path tcren
    path energetics
    path contact_metrics
    path stag_logits
    path pairs
    output:
    path 'module4_structure_evidence.tsv', emit: evidence
    path 'collect.summary',                emit: sm
    shell:
    '''
    set -euo pipefail
    STATS="";    [ "!{stats}"           != "NO_STATS" ]      && STATS="--stats !{stats}"
    TCREN="";    [ "!{tcren}"           != "NO_TCREN" ]      && TCREN="--tcren !{tcren}"
    ENERG="";    [ "!{energetics}"      != "NO_ENERGETICS" ] && ENERG="--energetics !{energetics}"
    CONTACTS=""; [ "!{contact_metrics}" != "NO_CONTACTS" ]   && CONTACTS="--contact-metrics !{contact_metrics}"
    STAG="";     [ "!{stag_logits}"     != "NO_STAG" ]       && STAG="--stag-logits !{stag_logits}"
    PAIRS="";    [ "!{pairs}"           != "NO_PAIRS" ]      && PAIRS="--pairs !{pairs}"
    python3 "$(command -v !{params.collect_script})" \
        $STATS $TCREN $ENERG $CONTACTS $STAG $PAIRS --out module4_structure_evidence.tsv
    NR=$(( $(wc -l < module4_structure_evidence.tsv) - 1 ))
    echo "Collected evidence [script=!{params.collect_script}]: ${NR} complex/complexes (per-arm evidence + pLDDT, no combined call)" \
        | tee collect.summary
    '''
    stub:
    """
    # one row per staged statistics file, so the stubbed DAG's row count matches its fan-out
    QC_COLS=''; QC_VALS=''
    if [ "${params.run_pyrosetta}" = "true" ]; then
      QC_COLS='\\tInteraction_dG_(REU)\\tBSA_(A2)\\tShape_Complementarity_(Sc)\\tPackStat_Score'
      QC_VALS='\\t-32.44\\t1812.50\\t0.671\\t0.602'
    fi
    printf "id\\tpeptide\\tallele\\tselected_as\\tlabel\\tplddt\\tiptm\\ttcr-pmhc_iptm\\tIpLDDT\\ttcren_score_sum\${QC_COLS}\\tcontacts_total\\tcontacts_cdr3_peptide\\tstag_logit_mean\\n" > module4_structure_evidence.tsv
    shopt -s nullglob
    N=0
    for f in *_statistics.json; do
      sid=\$(basename "\$f" _statistics.json)
      pep=''; allele=''; sel=''; label=''
      if [ "${pairs}" != "NO_PAIRS" ]; then
        read -r pep allele sel label <<< "\$(awk -F, -v id="\$sid" 'NR==1{for(i=1;i<=NF;i++) h[\$i]=i; next} \$(h["id"])==id{printf "%s %s %s %s", \$(h["peptide"]), \$(h["allele"]), ("selected_as" in h ? \$(h["selected_as"]) : "NA"), \$(h["label"])}' "${pairs}")"
      fi
      printf "%s\\t%s\\t%s\\t%s\\t%s\\t85.4\\t0.82\\t0.66\\t76.20\\t-4.525513\${QC_VALS}\\t2\\t1\\tNA\\n" "\$sid" "\$pep" "\$allele" "\$sel" "\$label" >> module4_structure_evidence.tsv
      N=\$(( N + 1 ))
    done
    echo "Collected evidence [script=${params.collect_script}]: \$N complex/complexes (per-arm evidence + pLDDT, no combined call)" > collect.summary
    """
}

process SELECT_CONTROLS {
    tag "select_controls"
    publishDir "${params.outdir}/samplesheet", mode: 'copy'
    input:
    path consolidated
    output:
    path 'pairs.csv',               emit: pairs
    path 'select_controls.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    # the deck: "Structural approach: ... taking 2 positive & 2 negative controls identified
    # in the sequence-based approach" -- so this arm models the sequence arm's selection.
    KEEP=""
    if [ -n "!{params.keep_peptides ?: ''}" ]; then
        KEEP="--keep $(echo "!{params.keep_peptides ?: ''}" | tr ',' ' ')"
    fi
    python3 "$(command -v !{params.select_controls_script})" \
        --consolidated "!{consolidated}" \
        --n-positive !{params.n_positive} --n-negative !{params.n_negative} \
        $KEEP --out pairs.csv
    NR=$(( $(wc -l < pairs.csv) - 1 ))
    echo "SELECT_CONTROLS [script=!{params.select_controls_script}]: ${NR} pair(s) selected from the sequence arm (top !{params.n_positive} / bottom !{params.n_negative} per clonotype)" \
        | tee select_controls.summary
    '''
    stub:
    """
    printf 'id,tcr_id,cdr3a,cdr3b,trav,traj,trbv,trbj,tcra_seq,tcrb_seq,peptide,allele,mhca_seq,mhcb_seq,label,selected_as,seq_percentile_mean,seq_arm_agreement,is_positive_control\n' > pairs.csv
    printf 'TCR1_positive_1,TCR1,CAVGPNNAGNMLTF,CASSLAPGATNEKLFF,,,,,,,GILGFVFTL,A*02:01,,,1,positive_control,100.0,both_high,1\n' >> pairs.csv
    printf 'TCR1_negative_2,TCR1,CAVGPNNAGNMLTF,CASSLAPGATNEKLFF,,,,,,,NLVPMVATV,A*02:01,,,0,negative,12.5,both_low,0\n' >> pairs.csv
    echo "SELECT_CONTROLS [script=${params.select_controls_script}]: 2 pair(s) selected from the sequence arm (top ${params.n_positive} / bottom ${params.n_negative} per clonotype)" > select_controls.summary
    """
}

process EVIDENCE_PLOTS {
    tag "evidence_plots"
    publishDir "${params.outdir}/plots", mode: 'copy'
    input:
    path evidence
    path stats
    path stag_logits
    output:
    path 'fig_*.png',                emit: figures, optional: true
    path 'fig_evidence_summary.tsv', emit: table,   optional: true
    path 'evidence_plots.summary',   emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    STATS=""; [ "!{stats}"       != "NO_STATS" ] && STATS="--stats !{stats}"
    STAG="";  [ "!{stag_logits}" != "NO_STAG"  ] && STAG="--stag-logits !{stag_logits}"
    python3 "$(command -v !{params.evidence_plots_script})" \
        --evidence "!{evidence}" $STATS $STAG --outdir .
    shopt -s nullglob
    NIMG=$(ls fig_*.png 2>/dev/null | wc -l)
    echo "Evidence plots [script=!{params.evidence_plots_script}]: ${NIMG} figure(s) (pLDDT, TCRen score, STAG logits)" \
        | tee evidence_plots.summary
    '''
    stub:
    """
    : > fig_plddt_per_model.png
    : > fig_tcren_score.png
    : > fig_stag_violin.png
    printf 'id\\tmetric\\tmean\\tmin\\tmax\\tn\\n' > fig_evidence_summary.tsv
    printf 'test_pep_1\\tplddt\\t84.25\\t83.1\\t85.4\\t2\\n' >> fig_evidence_summary.tsv
    echo "Evidence plots [script=${params.evidence_plots_script}]: 3 figure(s) (pLDDT, TCRen score, STAG logits)" > evidence_plots.summary
    """
}

process INTERFACE_PLOTS {
    tag "plots"
    publishDir "${params.outdir}/plots", mode: 'copy'
    input:
    path evidence
    path groups
    output:
    path 'plot*.png',          emit: figures, optional: true
    path 'interface_plots.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    # NB: not GROUPS -- that is a bash built-in array and the assignment is ignored
    GRP=""; [ "!{groups}" != "NO_GROUPS" ] && GRP="--groups !{groups}"
    python3 "$(command -v !{params.interface_plots_script})" \
        --table "!{evidence}" $GRP --outdir .
    shopt -s nullglob
    NIMG=$(ls plot*.png 2>/dev/null | wc -l)
    echo "Interface plots [script=!{params.interface_plots_script}]: ${NIMG} figure(s)" \
        | tee interface_plots.summary
    '''
    stub:
    """
    : > plot1_metrics_matrix.png
    : > plot2_dg_vs_shape.png
    : > plot3_bsa_vs_packstat.png
    echo "Interface plots [script=${params.interface_plots_script}]: 3 figure(s)" > interface_plots.summary
    """
}

// ============================================================================ sub-workflows

// the prep arm: samplesheet -> (stitchr) -> MHC resolution -> one row per triple
// the sequence arm: NetTCR-2.2 and pMTnet in parallel, consolidated onto one
// within-clonotype percentile scale, with the deck's diagnostics beside it
workflow SEQUENCE_ARM {
    take:
    seq_pairs
    controls
    main:
    no_repo = Channel.value(file("${projectDir}/assets/NO_NETTCR_REPO"))
    no_cdr12 = params.cdr12_table ? Channel.value(file(params.cdr12_table, checkIfExists: true))
                                  : Channel.value(file("${projectDir}/assets/NO_CDR12"))
    pm_repo = params.pmtnet_repo ? Channel.value(file(params.pmtnet_repo, checkIfExists: true))
                                 : Channel.value(file("${projectDir}/assets/NO_PMTNET_REPO"))
    pm_lib  = params.pmtnet_library ? Channel.value(file(params.pmtnet_library, checkIfExists: true))
                                    : Channel.value(file("${projectDir}/assets/NO_PMTNET_LIBRARY"))
    nt_repo = params.nettcr_repo ? Channel.value(file(params.nettcr_repo, checkIfExists: true))
                                 : no_repo

    nt_ch = Channel.empty(); nt_sm = Channel.empty()
    if (params.run_nettcr) {
        nt    = PREDICT_NETTCR(seq_pairs, nt_repo, no_cdr12)
        nt_ch = nt.predictions
        nt_sm = nt.sm
    }
    pm_ch = Channel.empty(); pm_sm = Channel.empty()
    if (params.run_pmtnet) {
        pm    = PREDICT_PMTNET(seq_pairs, pm_repo, pm_lib)
        pm_ch = pm.predictions
        pm_sm = pm.sm
    }

    nt_coll = nt_ch.collect().ifEmpty([])
    pm_coll = pm_ch.collect().ifEmpty([])

    cons = CONSOLIDATE_SEQ(nt_coll, pm_coll, controls)

    // concordance needs BOTH tools: a cross-tool figure with one tool is not a figure
    conc_sm = Channel.empty()
    if (params.run_concordance && params.run_nettcr && params.run_pmtnet) {
        conc_sm = SEQ_CONCORDANCE(nt_coll, pm_coll, controls).sm
    }
    diag_sm = Channel.empty()
    if (params.controls && params.run_nettcr && params.run_pmtnet) {
        diag_sm = CONTROL_DIAGNOSTICS(nt_coll, pm_coll, controls).sm
    }

    emit:
    consolidated = cons.consolidated
    nettcr  = nt_coll
    pmtnet  = pm_coll
    sm      = nt_sm.mix(pm_sm).mix(cons.sm)
    diag_sm = conc_sm.mix(diag_sm)
}

workflow PREPARE_PAIRS {
    take:
    pairs_file
    mhc_table
    main:
    stitched = params.run_stitchr ? STITCHR(pairs_file).pairs : pairs_file
    res      = RESOLVE_MHC(stitched, mhc_table)
    triples  = res.pairs
                  .splitCsv(header: true)
                  .map { row -> tuple(metaOf(row), row) }
    emit:
    pairs  = res.pairs
    triples = triples
    sm      = res.sm
}

// the structure arm proper
workflow STRUCTURE_ARM {
    take:
    triples
    ori_db
    tp_db
    tcrmodel2_scripts
    tcrmodel2_data
    pairs
    main:
    model = MODEL_TCRMODEL2(triples, ori_db, tp_db, tcrmodel2_scripts, tcrmodel2_data)

    if (params.unbound_refs) {
        MODEL_UB_PMHC(triples, ori_db, tp_db, tcrmodel2_scripts, tcrmodel2_data)
        MODEL_UB_TCR(triples, ori_db, tp_db, tcrmodel2_scripts, tcrmodel2_data)
    }

    // --dry_run resolves and records every triple but calls no external tool, so the
    // structures it leaves behind are placeholders: nothing downstream may score them.
    def scoring = !params.dry_run

    contacts_sm = Channel.empty()
    contacts_ch = Channel.value(file("${projectDir}/assets/NO_CONTACTS"))
    if (scoring) {
        contacts    = INTERFACE_CONTACTS(model.top)
        contacts_sm = contacts.sm
        contacts_ch = contacts.metrics_only.collect()
    }

    // TCRen: this arm's scoring step
    tcren_sm = Channel.empty()
    tcren_ch = Channel.value(file("${projectDir}/assets/NO_TCREN"))
    if (scoring && params.run_tcren) {
        peps     = params.tcren_peptides ? file(params.tcren_peptides, checkIfExists: true)
                                         : file("${projectDir}/assets/NO_TCREN_PEPTIDES")
        tcren    = SCORE_TCREN(model.top, peps)
        tcren_sm = tcren.sm
        tcren_ch = tcren.metrics_only.collect()
    }

    // PyRosetta: optional interface QC beside pLDDT, off by default
    energ_sm = Channel.empty()
    energ_ch = Channel.value(file("${projectDir}/assets/NO_ENERGETICS"))
    if (scoring && params.run_pyrosetta) {
        energ    = RELAX_SCORE_PYROSETTA(model.top)
        energ_sm = energ.sm
        energ_ch = energ.metrics_only.collect()
    }

    stag_ch = Channel.value(file("${projectDir}/assets/NO_STAG"))
    stag_sm = Channel.empty()
    if (scoring && params.stag_score_script) {
        stag  = SCORE_STAG_LLM(model.models, file(params.stag_score_script, checkIfExists: true))
        lg    = LOGIT_TABLE(stag.probabilities.collect())
        stag_ch = lg.logits
        stag_sm = stag.sm.mix(lg.sm)
    } else if (scoring && params.stag_probabilities) {
        lg    = LOGIT_TABLE(Channel.fromPath(params.stag_probabilities, checkIfExists: true).collect())
        stag_ch = lg.logits
        stag_sm = lg.sm
    }

    coll = COLLECT_M4(
        model.stats_only.collect(),
        tcren_ch,
        energ_ch,
        contacts_ch,
        stag_ch,
        pairs
    )

    emit:
    evidence = coll.evidence
    stats    = model.stats_only.collect()
    stag     = stag_ch
    model_sm = model.sm
    score_sm = contacts_sm.mix(tcren_sm).mix(energ_sm).mix(stag_sm)
    collect_sm = coll.sm
}

// the figure arm, re-entrant on an existing evidence table
workflow PLOT_ARM {
    take:
    evidence
    stats
    stag_logits
    main:
    grp = params.groups ? file(params.groups, checkIfExists: true)
                        : file("${projectDir}/assets/NO_GROUPS")
    // the deck's own figures: per-PDB pLDDT, TCRen score per control, STAG logit violins
    ev = EVIDENCE_PLOTS(evidence, stats, stag_logits)
    // the interface-QC panels run_pyrosetta.py drew, only when that optional arm ran:
    // without it the evidence table carries no dG/BSA/Sc/PackStat for them to plot
    qc_sm = Channel.empty()
    if (params.run_pyrosetta) {
        qc_sm = INTERFACE_PLOTS(evidence, grp).sm
    }
    emit:
    plots_sm = ev.sm.mix(qc_sm)
}

// ---- thin entry points -------------------------------------------------------

// re-run only the figures on an existing evidence table
workflow PLOTS {
    if (!params.evidence) { error "-entry PLOTS needs --evidence <module4_structure_evidence.tsv>" }
    st = params.stats_glob
            ? Channel.fromPath(params.stats_glob, checkIfExists: true).collect()
            : Channel.value(file("${projectDir}/assets/NO_STATS"))
    sg = params.stag_logits
            ? Channel.value(file(params.stag_logits, checkIfExists: true))
            : Channel.value(file("${projectDir}/assets/NO_STAG"))
    PLOT_ARM(Channel.fromPath(params.evidence, checkIfExists: true), st, sg)
}

// run the sequence arm alone and stop at its consolidated table
workflow SEQ {
    if (!params.seq_pairs) {
        error "-entry SEQ needs --seq_pairs <csv> (clonotype x peptide x allele pairs to score)"
    }
    ctl = params.controls ? file(params.controls, checkIfExists: true)
                          : file("${projectDir}/assets/NO_CONTROLS")
    sq = SEQUENCE_ARM(Channel.value(file(params.seq_pairs, checkIfExists: true)),
                      Channel.value(ctl))
    if (params.run_shap) {
        pm_repo = params.pmtnet_repo ? file(params.pmtnet_repo, checkIfExists: true)
                                     : file("${projectDir}/assets/NO_PMTNET_REPO")
        pm_lib  = params.pmtnet_library ? file(params.pmtnet_library, checkIfExists: true)
                                        : file("${projectDir}/assets/NO_PMTNET_LIBRARY")
        shp = params.shap_pairs ? Channel.value(file(params.shap_pairs, checkIfExists: true))
                                : sq.consolidated
        PMTNET_SHAP(shp, Channel.value(pm_repo), Channel.value(pm_lib))
    }
    sq.consolidated.subscribe { println "  Sequence arm -> ${params.outdir}/sequence/seq_consolidated.tsv" }
}

// build a samplesheet from the clonotype x peptide design, then stop
workflow SAMPLESHEET {
    if (!params.labels) { error "-entry SAMPLESHEET needs --labels <design csv> (the clonotype x peptide pairs)" }
    mst = params.master     ? file(params.master, checkIfExists: true)     : file("${projectDir}/assets/NO_MASTER")
    tdb = params.tcr_db     ? file(params.tcr_db, checkIfExists: true)     : file("${projectDir}/assets/NO_TCR_DB")
    amp = params.allele_map ? file(params.allele_map, checkIfExists: true) : file("${projectDir}/assets/NO_ALLELE_MAP")
    bs = BUILD_SAMPLESHEET(file(params.labels, checkIfExists: true), mst, tdb, amp)
    bs.pairs.subscribe { println "  Samplesheet -> ${params.outdir}/samplesheet/pairs.csv" }
}

// ============================================================================ main
workflow {

    // The structure arm models the controls the SEQUENCE arm selected: give it the sequence
    // arm's consolidated table (--consolidated) and SELECT_CONTROLS picks the top/bottom N per
    // clonotype, or give it an explicit samplesheet (--pairs) and skip the selection.
    def routes = [params.seq_pairs, params.consolidated, params.pairs].count { it }
    if (routes > 1) {
        error "--seq_pairs, --consolidated and --pairs are three ways into the same DAG and are\n" +
              "  mutually exclusive: run the sequence arm here (--seq_pairs), start from a\n" +
              "  sequence-arm table it already produced (--consolidated), or name the complexes\n" +
              "  to model yourself (--pairs). Pick one."
    }
    if (routes == 0) {
        error "Give --seq_pairs <csv> to run BOTH arms (the deck's order: the sequence arm scores\n" +
              "  every clonotype x peptide pair, then the structure arm models the top\n" +
              "  ${params.n_positive} / bottom ${params.n_negative} per clonotype), or --consolidated <seq_consolidated.tsv> to start\n" +
              "  from a sequence-arm table you already have, or --pairs <samplesheet csv> to model\n" +
              "  an explicit set.\n" +
              "  A samplesheet can also be built from a clonotype x peptide design with:\n" +
              "      -entry SAMPLESHEET --labels labels.csv"
    }
    if (!params.dry_run) {
        if (!params.ori_db) {
            error "Missing --ori_db (AlphaFold database with pdb_mmcif and params).\n" +
                  "  run_all_models.sh hardcoded /home/ubuntu/neoantigen_pipeline/tcrmodel2/scripts here; it is a param now."
        }
        if (!params.tp_db) {
            error "Missing --tp_db (TCRmodel2 TCR-pMHC database: uniref90.tcrmhc.fasta, mgnify.fasta, small_bfd.tcrmhc.fasta, pdb_seqres.txt, uniprot.tcrmhc.fasta)"
        }
    }
    if (params.stag_score_script && params.stag_probabilities) {
        error "--stag_score_script and --stag_probabilities are mutually exclusive: either score the structures or supply probabilities, not both"
    }
    if (params.run_tcren && !params.dry_run && !params.tcren_potential) {
        error "--run_tcren needs --tcren_potential <matrix>, and it has no default on purpose.\n" +
              "  TCRen ships several potential matrices (native141226, released_tcren2,\n" +
              "  original_tcren, karnaukhov2022) and only the archived original_tcren corresponds\n" +
              "  to the published benchmark (median cognate rank 19%, ROC AUC ~0.7). An unpinned\n" +
              "  matrix makes scores incomparable between runs, so the module will not guess one.\n" +
              "  Set --run_tcren false to run without this arm's scoring step."
    }

    def mhcTable = params.mhc_table ? file(params.mhc_table, checkIfExists: true)
                                    : file("${projectDir}/assets/mhc_sequences.tsv", checkIfExists: true)
    def oriDb = params.ori_db ? file(params.ori_db, checkIfExists: true) : file("${projectDir}/assets/NO_ORI_DB")
    def tpDb  = params.tp_db  ? file(params.tp_db, checkIfExists: true)  : file("${projectDir}/assets/NO_TP_DB")
    def t2s   = params.tcrmodel2_scripts ? file(params.tcrmodel2_scripts, checkIfExists: true)
                                         : file("${projectDir}/assets/NO_TCRMODEL2_SCRIPTS")
    def t2d   = params.tcrmodel2_data ? file(params.tcrmodel2_data, checkIfExists: true)
                                      : file("${projectDir}/assets/NO_TCRMODEL2_DATA")

    def stagMode = params.stag_score_script ? "scored (${params.stag_score_script})"
                 : (params.stag_probabilities ? "probabilities supplied" : 'skipped (no scorer supplied)')

    println """
    ===========================================================================
     Module_4  |  TCR reactivity -- STRUCTURE AND ENERGETICS ARM
     input      : ${params.seq_pairs ? "sequence arm runs here on ${params.seq_pairs}, then top ${params.n_positive} / bottom ${params.n_negative} per clonotype" : (params.consolidated ? "sequence-arm table: ${params.consolidated} (top ${params.n_positive} / bottom ${params.n_negative} per clonotype)" : "samplesheet: ${params.pairs}")}
     seq arm    : ${params.seq_pairs ? "NetTCR-2.2 ${params.run_nettcr ? 'on' : 'off'}, pMTnet ${params.run_pmtnet ? 'on' : 'off'}, SHAP ${params.run_shap ? params.shap_method : 'off'}, controls ${params.controls ?: 'none'}" : 'not run here'}
     mhc table  : ${mhcTable}
     ori_db     : ${params.ori_db ?: '(dry run)'}
     tp_db      : ${params.tp_db ?: '(dry run)'}
     tcrmodel2  : scripts/ vendored at bin/scripts${params.tcrmodel2_scripts ? " + overlay ${params.tcrmodel2_scripts}" : ' (no mhc_hmm overlay given)'}
     tcrmodel2 data: ${params.tcrmodel2_data ?: 'NOT SUPPLIED -- templates and pdb_seqres are external'}
     stitchr    : ${params.run_stitchr ? 'yes' : 'no'}
     unbound    : ${params.unbound_refs ? 'pMHC + TCR reference models' : 'no'}
     TCRen      : ${params.run_tcren ? "yes, potential=${params.tcren_potential ?: '(dry run)'}" : 'skipped'}
     STAG-LLM   : ${stagMode}
     interface QC: ${params.run_pyrosetta ? "PyRosetta, interface ${params.interface}" : 'skipped (off by default)'}
     plots      : ${params.run_plots ? 'yes' : 'no'}
     dry run    : ${params.dry_run}
     NOTE: per-arm evidence only. The arms are reported side by side and are not
           collapsed into a reactive/not-reactive call; treat the output as a flag.
           Neither TCRen nor PyRosetta computes a ddG -- see bin/README.txt.
    ===========================================================================
    """.stripIndent()

    int total = 4 + (params.run_plots ? 1 : 0)

    sel_sm = Channel.empty()
    seq_sm = Channel.empty()
    if (params.seq_pairs) {
        // the deck's order: score every pair, consolidate, then select what to model
        ctl = params.controls ? file(params.controls, checkIfExists: true)
                              : file("${projectDir}/assets/NO_CONTROLS")
        sq  = SEQUENCE_ARM(Channel.value(file(params.seq_pairs, checkIfExists: true)),
                           Channel.value(ctl))
        seq_sm     = sq.sm.mix(sq.diag_sm)
        sel        = SELECT_CONTROLS(sq.consolidated)
        pairs_file = sel.pairs
        sel_sm     = sel.sm
        if (params.run_shap) {
            pm_repo = params.pmtnet_repo ? file(params.pmtnet_repo, checkIfExists: true)
                                         : file("${projectDir}/assets/NO_PMTNET_REPO")
            pm_lib  = params.pmtnet_library ? file(params.pmtnet_library, checkIfExists: true)
                                            : file("${projectDir}/assets/NO_PMTNET_LIBRARY")
            shp = params.shap_pairs ? Channel.value(file(params.shap_pairs, checkIfExists: true))
                                    : sel.pairs
            seq_sm = seq_sm.mix(PMTNET_SHAP(shp, Channel.value(pm_repo), Channel.value(pm_lib)).sm)
        }
    } else if (params.consolidated) {
        sel        = SELECT_CONTROLS(file(params.consolidated, checkIfExists: true))
        pairs_file = sel.pairs
        sel_sm     = sel.sm
    } else {
        pairs_file = Channel.value(file(params.pairs, checkIfExists: true))
    }

    prep = PREPARE_PAIRS(pairs_file, mhcTable)
    seq_sm.mix(sel_sm).mix(prep.sm).collect().subscribe {
        stageBar(1, total, 'Selecting controls and resolving clonotype x peptide x allele triples',
                 params.consolidated ? 'selected from the sequence arm' : 'samplesheet resolved')
    }

    arm = STRUCTURE_ARM(prep.triples, oriDb, tpDb, t2s, t2d, prep.pairs)
    arm.model_sm.collect().subscribe   { l -> stageBar(2, total, 'Modelling TCR-pMHC complexes (TCRmodel2)', "${l.size()} complex/complexes") }
    arm.score_sm.collect().subscribe   { l -> stageBar(3, total, 'Scoring interfaces (energetics, contacts, STAG)', "${l.size()} scoring job(s)") }
    arm.collect_sm.collect().subscribe { stageBar(4, total, 'Collecting structure-arm evidence', 'module4_structure_evidence.tsv') }

    if (params.run_plots && !params.dry_run) {
        pl = PLOT_ARM(arm.evidence, arm.stats, arm.stag)
        pl.plots_sm.collect().subscribe { l -> stageBar(total, total, 'Interface figures', "${l.size()} plot job(s)") }
    }

    workflow.onComplete = {
        if (workflow.success) println "  ${renderBar(total, total)}"
        println ''
        println (workflow.success
            ? "  Module_4 (${params.seq_pairs ? 'both arms' : 'structure arm'}) complete  ->  ${params.outdir}/  (status: OK)"
            : "  Module_4 FAILED  (see .nextflow.log)")
    }
}
