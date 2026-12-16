#!/usr/bin/env nextflow
// ===============================================================================
//  Module_4.nf  --  TCR reactivity: STRUCTURE AND ENERGETICS ARM (Module 4)
// -------------------------------------------------------------------------------
//  Per the root README, Module 4 has two independent arms that are deliberately
//  kept separate and are NOT collapsed into a single call. This file implements the
//  structure arm only:
//
//      TCRmodel2 builds the pMHC-TCR interface from CDR3a/b, TCRa/b and MHC
//      sequences; interface energetics and packing are computed on the relaxed
//      complex; interface hydrophobicity is mapped per contact; STAG-LLM scores
//      reactivity from the predicted structures. Model confidence is pLDDT.
//
//  The sequence arm (NetTCR-2.2, pMTnet, consolidated on a within-clonotype
//  percentile scale) is NOT here: no wrapper for either predictor was supplied.
//  It belongs in its own file/sub-workflow so the two arms stay separable.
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
//  NOT UPLOADED -- these are real gaps, not oversights (see bin/README.txt):
//    * the TCRmodel2 `scripts/` package (parse_tcr_seq, pdb_utils, pmhc_templates,
//      seq_utils, tcr_utils) is imported by all three drivers and is not in the repo.
//      Point --tcrmodel2_scripts at a checkout of it; the process puts it on PYTHONPATH.
//    * the STAG-LLM scoring script. check_contacts.sh shows its input is pickled
//      hetero-graphs under hetero_edge_graphs/, but neither the graph builder nor the
//      scorer was supplied, and get_logit_dataframe.py hardcoded one run's output
//      probabilities. Supply a scorer with --stag_score_script, or feed probabilities
//      straight in with --stag_probabilities; without either, the STAG arm is skipped
//      and the evidence table simply has no STAG column.
//    * TCRen. The README names it for interface ddG; the uploaded energetics is
//      PyRosetta's InterfaceAnalyzerMover. This module implements what was uploaded.
//
//  The absolute /home/ubuntu paths that run_all_models.sh passed as --ori_db are now
//  --ori_db / --tp_db params with checkIfExists.
//
//  RUN:
//    nextflow run Module_4.nf \
//      --pairs assets/pairs_example.csv --mhc_table assets/mhc_sequences.tsv \
//      --ori_db /data/alphafold --tp_db /data/tcrmodel2/databases \
//      --tcrmodel2_scripts /opt/tcrmodel2
//
//    # whole DAG, no GPU and no external tools:
//    nextflow run Module_4.nf -stub --pairs assets/pairs_example.csv --ori_db . --tp_db .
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
params.mhc_table          = null   // allele -> MHC sequence table; default assets/mhc_sequences.tsv
params.ori_db             = null   // AlphaFold database (pdb_mmcif + params) -- was /home/ubuntu/...
params.tp_db              = null   // TCRmodel2 TCR-pMHC database
params.tcrmodel2_scripts  = null   // checkout of the TCRmodel2 `scripts/` package (not vendored)
params.evidence           = null   // for -entry PLOTS: an existing evidence table
params.groups             = null   // id/group/type table for the positive-vs-control panel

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
params.energetics         = 'tcren'  // tcren | pyrosetta | none -- see the note below
params.tcren_script       = null     // NOT SUPPLIED: the TCRen wrapper the deck's arm needs
params.tcren_potential    = null     // TCRen's statistical potential / parameter table
params.outdir             = 'results_module4'
params.dry_run            = false  // resolve + validate every triple, call no external tool

// script names (params so they can be corrected without touching processes)
params.samplesheet_script  = 'm4_build_samplesheet.py'
params.stitchr_script      = 'm4_stitchr_fill.py'
params.resolve_mhc_script  = 'm4_resolve_mhc.py'
params.tcrmodel2_script    = 'run_tcrmodel2.py'
params.tcrmodel2_ub_pmhc_script = 'run_tcrmodel2_ub_pmhc.py'
params.tcrmodel2_ub_tcr_script  = 'run_tcrmodel2_ub_tcr.py'
params.relax_score_script  = 'm4_relax_score.py'
params.evidence_plots_script = 'm4_evidence_plots.py'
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
    # the TCRmodel2 `scripts/` package is imported by the driver and is NOT vendored here
    # a real checkout is a directory; the NO_TCRMODEL2_SCRIPTS sentinel is an empty file
    if [ -d "!{tcrmodel2_scripts}" ]; then
        export PYTHONPATH="$(readlink -f "!{tcrmodel2_scripts}"):${PYTHONPATH:-}"
    fi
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
    output:
    tuple val(meta), path("ub_pmhc_${meta.id}"), emit: structures
    path "${meta.id}_ub_pmhc.summary",            emit: sm
    shell:
    '''
    set -euo pipefail
    if [ -d "!{tcrmodel2_scripts}" ]; then
        export PYTHONPATH="$(readlink -f "!{tcrmodel2_scripts}"):${PYTHONPATH:-}"
    fi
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
    output:
    tuple val(meta), path("ub_tcr_${meta.id}"), emit: structures
    path "${meta.id}_ub_tcr.summary",            emit: sm
    shell:
    '''
    set -euo pipefail
    if [ -d "!{tcrmodel2_scripts}" ]; then
        export PYTHONPATH="$(readlink -f "!{tcrmodel2_scripts}"):${PYTHONPATH:-}"
    fi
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
    publishDir "${params.outdir}/energetics", mode: 'copy', pattern: '*_tcren_*.tsv'
    publishDir "${params.outdir}/energetics", mode: 'copy', pattern: '*.summary'
    input:
    tuple val(meta), path(pdb)
    path tcren_script
    path tcren_potential
    output:
    tuple val(meta), path("${meta.id}_tcren_summary.tsv"), emit: metrics
    path "${meta.id}_tcren_summary.tsv",                   emit: metrics_only
    path "${meta.id}_tcren_residues.tsv",                  emit: residues, optional: true
    path "${meta.id}_tcren.summary",                       emit: sm
    shell:
    '''
    set -euo pipefail
    # TCRen is the interface-ddG and packing tool the module is specified around: it computes
    # a per-residue ddG over the interface, which is then summed over the sequence to give one
    # value per complex ("summed ddG over sequence"). NO TCRen WRAPPER WAS UPLOADED, so the
    # contract assumed here is minimal and will need adjusting to the real CLI:
    #     <script> --pdb <complex.pdb> --id <job id>
    #              [--potential <table>] [--mhc-chains A --peptide-chains C --tcr-chains D E]
    #              --out <summary tsv> --residues-out <per-residue tsv>
    # The summary TSV must carry a 'tcren_ddg_sum' column; COLLECT_M4 joins on the job id.
    POT=""; [ "!{tcren_potential}" != "NO_TCREN_POTENTIAL" ] && POT="--potential !{tcren_potential}"
    python3 "$(readlink -f "!{tcren_script}")" \
        --pdb "!{pdb}" --id "!{meta.id}" $POT \
        --mhc-chains !{params.mhc_chains} \
        --peptide-chains !{params.peptide_chains} \
        --tcr-chains !{params.tcr_chains} \
        --out "!{meta.id}_tcren_summary.tsv" \
        --residues-out "!{meta.id}_tcren_residues.tsv"
    DDG=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $(h["tcren_ddg_sum"])}' \
            "!{meta.id}_tcren_summary.tsv" | head -1)
    echo "TCRen energetics [script=!{tcren_script}]: !{meta.id} summed ddG=${DDG}" \
        | tee "!{meta.id}_tcren.summary"
    '''
    stub:
    """
    printf 'id\\ttcren_ddg_sum\\ttcren_packing\\tn_interface_residues\\n' > ${meta.id}_tcren_summary.tsv
    printf '${meta.id}\\t-4.525513\\t0.643\\t18\\n' >> ${meta.id}_tcren_summary.tsv
    printf 'id\\tchain\\tresidue\\tresname\\ttcren_ddg\\n' > ${meta.id}_tcren_residues.tsv
    printf '${meta.id}\\tC\\t5\\tTRP\\t-1.204\\n${meta.id}\\tE\\t109\\tSER\\t-0.318\\n' >> ${meta.id}_tcren_residues.tsv
    echo "TCRen energetics [script=${params.tcren_script ?: 'STUB'}]: ${meta.id} summed ddG=-4.525513" > ${meta.id}_tcren.summary
    """
}

process RELAX_SCORE_PYROSETTA {
    tag "${meta.id}"
    publishDir "${params.outdir}/energetics", mode: 'copy', pattern: '*_relaxed.pdb'
    publishDir "${params.outdir}/energetics", mode: 'copy', pattern: '*_interface_energetics.tsv'
    publishDir "${params.outdir}/energetics", mode: 'copy', pattern: '*.summary'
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
    ENERG="";    [ "!{energetics}"      != "NO_ENERGETICS" ] && ENERG="--energetics !{energetics}"
    CONTACTS=""; [ "!{contact_metrics}" != "NO_CONTACTS" ]   && CONTACTS="--contact-metrics !{contact_metrics}"
    STAG="";     [ "!{stag_logits}"     != "NO_STAG" ]       && STAG="--stag-logits !{stag_logits}"
    PAIRS="";    [ "!{pairs}"           != "NO_PAIRS" ]      && PAIRS="--pairs !{pairs}"
    python3 "$(command -v !{params.collect_script})" \
        $STATS $ENERG $CONTACTS $STAG $PAIRS --out module4_structure_evidence.tsv
    NR=$(( $(wc -l < module4_structure_evidence.tsv) - 1 ))
    echo "Collected evidence [script=!{params.collect_script}]: ${NR} complex/complexes (per-arm evidence + pLDDT, no combined call)" \
        | tee collect.summary
    '''
    stub:
    """
    # one row per staged statistics file, so the stubbed DAG's row count matches its fan-out
    printf 'id\\tpeptide\\tallele\\tlabel\\tplddt\\tiptm\\ttcr-pmhc_iptm\\tIpLDDT\\tInteraction_dG_(REU)\\tBSA_(A2)\\tShape_Complementarity_(Sc)\\tPackStat_Score\\tcontacts_total\\tcontacts_cdr3_peptide\\tstag_logit_mean\\n' > module4_structure_evidence.tsv
    shopt -s nullglob
    N=0
    for f in *_statistics.json; do
      sid=\$(basename "\$f" _statistics.json)
      pep=''; allele=''; label=''
      if [ "${pairs}" != "NO_PAIRS" ]; then
        read -r pep allele label <<< "\$(awk -F, -v id="\$sid" 'NR==1{for(i=1;i<=NF;i++) h[\$i]=i; next} \$(h["id"])==id{print \$(h["peptide"]), \$(h["allele"]), \$(h["label"])}' "${pairs}")"
      fi
      printf '%s\\t%s\\t%s\\t%s\\t85.4\\t0.82\\t0.66\\t76.20\\t-32.44\\t1812.50\\t0.671\\t0.602\\t2\\t1\\tNA\\n' "\$sid" "\$pep" "\$allele" "\$label" >> module4_structure_evidence.tsv
      N=\$(( N + 1 ))
    done
    echo "Collected evidence [script=${params.collect_script}]: \$N complex/complexes (per-arm evidence + pLDDT, no combined call)" > collect.summary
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
    pairs
    main:
    model = MODEL_TCRMODEL2(triples, ori_db, tp_db, tcrmodel2_scripts)

    if (params.unbound_refs) {
        MODEL_UB_PMHC(triples, ori_db, tp_db, tcrmodel2_scripts)
        MODEL_UB_TCR(triples, ori_db, tp_db, tcrmodel2_scripts)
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

    energ_sm = Channel.empty()
    energ_ch = Channel.value(file("${projectDir}/assets/NO_ENERGETICS"))
    if (scoring && params.run_energetics) {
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
        energ_ch,
        contacts_ch,
        stag_ch,
        pairs
    )

    emit:
    evidence = coll.evidence
    model_sm = model.sm
    score_sm = contacts_sm.mix(energ_sm).mix(stag_sm)
    collect_sm = coll.sm
}

// the figure arm, re-entrant on an existing evidence table
workflow PLOT_ARM {
    take:
    evidence
    main:
    grp = params.groups ? file(params.groups, checkIfExists: true)
                        : file("${projectDir}/assets/NO_GROUPS")
    pl = INTERFACE_PLOTS(evidence, grp)
    emit:
    plots_sm = pl.sm
}

// ---- thin entry points -------------------------------------------------------

// re-run only the figures on an existing evidence table
workflow PLOTS {
    if (!params.evidence) { error "-entry PLOTS needs --evidence <module4_structure_evidence.tsv>" }
    PLOT_ARM(Channel.fromPath(params.evidence, checkIfExists: true))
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

    if (!params.pairs) {
        error "Missing --pairs (samplesheet CSV: id,tcr_id,cdr3a,cdr3b,peptide,allele[,tcra_seq,tcrb_seq,mhca_seq,label]).\n" +
              "  Build one from a clonotype x peptide design with:  -entry SAMPLESHEET --labels labels.csv"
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

    def mhcTable = params.mhc_table ? file(params.mhc_table, checkIfExists: true)
                                    : file("${projectDir}/assets/mhc_sequences.tsv", checkIfExists: true)
    def oriDb = params.ori_db ? file(params.ori_db, checkIfExists: true) : file("${projectDir}/assets/NO_ORI_DB")
    def tpDb  = params.tp_db  ? file(params.tp_db, checkIfExists: true)  : file("${projectDir}/assets/NO_TP_DB")
    def t2s   = params.tcrmodel2_scripts ? file(params.tcrmodel2_scripts, checkIfExists: true)
                                         : file("${projectDir}/assets/NO_TCRMODEL2_SCRIPTS")

    def stagMode = params.stag_score_script ? "scored (${params.stag_score_script})"
                 : (params.stag_probabilities ? "probabilities supplied" : 'skipped (no scorer supplied)')

    println """
    ===========================================================================
     Module_4  |  TCR reactivity -- STRUCTURE AND ENERGETICS ARM
     pairs      : ${params.pairs}
     mhc table  : ${mhcTable}
     ori_db     : ${params.ori_db ?: '(dry run)'}
     tp_db      : ${params.tp_db ?: '(dry run)'}
     tcrmodel2  : ${params.tcrmodel2_scripts ?: 'NOT SUPPLIED -- the scripts/ package is not vendored'}
     stitchr    : ${params.run_stitchr ? 'yes' : 'no'}
     unbound    : ${params.unbound_refs ? 'pMHC + TCR reference models' : 'no'}
     energetics : ${params.run_energetics ? "PyRosetta, interface ${params.interface}" : 'skipped'}
     STAG-LLM   : ${stagMode}
     plots      : ${params.run_plots ? 'yes' : 'no'}
     dry run    : ${params.dry_run}
     NOTE: the sequence arm (NetTCR-2.2 / pMTnet) is not part of this file; the
           README keeps the arms separate and this module reports per-arm evidence.
    ===========================================================================
    """.stripIndent()

    int total = 4 + (params.run_plots ? 1 : 0)

    prep = PREPARE_PAIRS(file(params.pairs, checkIfExists: true), mhcTable)
    prep.sm.collect().subscribe { stageBar(1, total, 'Resolving clonotype x peptide x allele triples', 'samplesheet resolved') }

    arm = STRUCTURE_ARM(prep.triples, oriDb, tpDb, t2s, prep.pairs)
    arm.model_sm.collect().subscribe   { l -> stageBar(2, total, 'Modelling TCR-pMHC complexes (TCRmodel2)', "${l.size()} complex/complexes") }
    arm.score_sm.collect().subscribe   { l -> stageBar(3, total, 'Scoring interfaces (energetics, contacts, STAG)', "${l.size()} scoring job(s)") }
    arm.collect_sm.collect().subscribe { stageBar(4, total, 'Collecting structure-arm evidence', 'module4_structure_evidence.tsv') }

    if (params.run_plots && !params.dry_run) {
        pl = PLOT_ARM(arm.evidence)
        pl.plots_sm.collect().subscribe { l -> stageBar(total, total, 'Interface figures', "${l.size()} plot job(s)") }
    }

    workflow.onComplete = {
        if (workflow.success) println "  ${renderBar(total, total)}"
        println ''
        println (workflow.success
            ? "  Module_4 (structure arm) complete  ->  ${params.outdir}/  (status: OK)"
            : "  Module_4 FAILED  (see .nextflow.log)")
    }
}
