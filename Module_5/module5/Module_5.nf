#!/usr/bin/env nextflow
// ===============================================================================
//  Module_5.nf  --  Immunogenicity: calibrated log-odds (Module 5)
// -------------------------------------------------------------------------------
//  Dispatch on --calibration {iedb|tesla}, the way Module_3 dispatches on
//  --class / --predictor:
//    --calibration iedb   -> joint_llr_calibration.py  (one logistic fit on
//                            log10 MHCflurry % + log10 PRIME %Rank against IEDB labels,
//                            per-allele, gated)                -> joint_llr.tsv
//    --calibration tesla  -> tesla_calibration.py      (multi-allelic, GroupKFold by
//                            patient, PR-AUC beside ROC-AUC)   -> tesla_llr.tsv
//    --calibration tesla --allele <X>  -> REJECTED (the TESLA arm is multi-allelic;
//                            --allele is the IEDB arm's single calibrated allele)
//
//  Flow (evidence fans out per peptide file, fans back in at the gate table):
//
//    peptides ──┬─ SELF_DISTANCE   (BLOSUM62 scan of the reviewed human proteome)
//               └─ ATLAS_DISTANCE  (same scan vs the HLA Ligand Atlas; classes kept apart)
//                        │
//                        ├─ COMBINE_TABLES  self_distance.tsv / atlas_distance.tsv
//                        ├─ ANCHOR_MISMATCH (one instance per axis: anchor vs TCR-facing)
//                        │
//     iedb arm:          └─ BUILD_GATES ──────── CALIBRATE_JOINT_LLR -> joint_llr.tsv
//     tesla arm:         └─ BUILD_TESLA_SCORES ─ CALIBRATE_TESLA     -> tesla_llr.tsv
//                                                      │
//                                                      └─ PLOT_ARM_5  (-entry PLOTS)
//
//  Real script interfaces (from the uploaded code):
//    nearest_self_distance.py  --peptide-file <f> --proteome <fasta> --out <tsv>
//                              [--plot <png> --chunk N]
//    ligand_atlas_distance.py  --atlas <tsv> --peptide-file <f> --out <tsv>
//                              [--plot --fasta-out --class1-maxlen --seq-col --class-col]
//    anchor_aware_mismatch.py  --table <self_|atlas_distance.tsv> --out <tsv>
//                              [--plot --secondary-anchors --target-col --query-col]
//    joint_llr_calibration.py  --bg-mhc <1+ tsv> --bg-prime --iedb --panel-mhc
//                              --panel-prime --mhc-col --prime-col --allele [--gates
//                              --q-max --self-min --binding-max --conflict --floor --plot]
//    tesla_calibration.py      --tesla <xlsx|tsv>+ --scores --tesla-cols --pipeline-cols
//                              --log-cols --folds --out --metrics-out [--plot]
//    plot_self_distance_dumbell.py --table self_distance.tsv [--top --label-col --out]
//    plot_PRIME_heatmap.py     --prime <f> --positives <f>+ --rank-col [--restriction-map]
//    module5_summary_heatmaps.py --table <ranked csv> [--outdir --foreignness-col
//                              --dissimilarity-col --floor --atlas-hits]
//
//  CLI ADDED (uploaded scripts whose filenames were hardcoded; logic unchanged):
//    merge_panel_tables.py  -> BUILD_GATES         (gate table)
//    merge_tesla_inputs.py  -> BUILD_TESLA_SCORES  (my_scores.tsv)
//    new_mhcflurry_run.py   -> PREDICT_MHCFLURRY   (per single-allele genotype)
//  PROVIDED (inferred, replace if you have your own):
//    fetch_hla_ligand_atlas.py -> FETCH_ATLAS, generalised from get_hla_ligand.py
//
//  NOT WRAPPED -- supplied as inputs, not computed here (see assets/README.txt):
//    * PRIME. Every calibration and the PRIME heatmap consume PRIME output
//      (%Rank_<allele>), but no PRIME wrapper was uploaded, so --panel_prime /
//      --bg_prime / --prime are supplied files. GUESS: if PRIME should be a process,
//      it drops in beside PREDICT_MHCFLURRY with the same peptide x allele input.
//    * antigen.garnish foreignness / dissimilarity. set_antigen_garnish.sh only installs
//      the ~2 GB reference data; the R call that produces the two columns was not
//      uploaded. PLOT_SUMMARY_HEATMAPS therefore takes a ranked table that already
//      carries them (--foreignness_table), and is skipped when it is not given.
//
//  NOTES baked in from the real code:
//    * MHCflurry is run PER SINGLE-ALLELE GENOTYPE (new_mhcflurry_run.py), never
//      row-wise over a multi-allele genotype: Class1PresentationPredictor otherwise
//      returns the best allele of the list it was given, and that best-of-N percentile
//      would go straight into the logistic fit. run_mhcflurry_predictor_standalone.py
//      is kept in bin/ for reference but is not dispatched.
//    * --mhc-col must name the SAME column in the background and panel tables; that is a
//      run-level invariant, so the main workflow checks both headers before launching.
//    * plot scripts set matplotlib Agg themselves; processes export MPLBACKEND=Agg anyway.
//    * all python is invoked as `python3 "$(command -v <script>)"`, as in Module_3.
//
//  RUN:
//    nextflow run Module_5.nf --calibration iedb \
//      --peptides 'results_module3/predictions/pred_*.tsv' \
//      --proteome assets/uniprotkb_proteome_UP000005640_reviewed.fasta \
//      --atlas assets/hla_ligand_atlas.tsv \
//      --panel_mhc panel_mhcflurry.tsv --panel_prime prime_set_res_1.txt \
//      --bg_mhc 'mhcflurry_presentation_output_*.tsv' --bg_prime prime_set_res_1.txt \
//      --iedb tcell_table_export.tsv --group_fdr results_module2/group_fdr_recovery.tsv \
//      --allele 'HLA-A*11:01' --mhc_col presentation_percentile
//
//    # TESLA arm
//    nextflow run Module_5.nf --calibration tesla --peptides mmc4_peps.txt \
//      --proteome ... --atlas ... --tesla mmc4.xlsx --prime prime_mmc4_res.tsv \
//      --panel_alleles mmc4_pep_hla.tsv
//
//    # re-run only the figures on existing tables:
//    nextflow run Module_5.nf -entry PLOTS --self_distance results_module5/distances/self_distance.tsv
// ===============================================================================

nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------- params
params.peptides        = null        // glob or file (1..N) of candidate peptides
params.proteome        = null        // reviewed human proteome FASTA (UniProt, no TrEMBL)
params.atlas           = null        // HLA Ligand Atlas release TSV
params.fetch_atlas     = false       // fetch the Atlas instead of supplying --atlas (network)
params.atlas_release   = '2020.12'   // Atlas release to fetch
params.group_fdr       = null        // Module 2 group_fdr_recovery.tsv (q-value gate); optional

params.calibration     = 'iedb'      // iedb | tesla

// --- iedb arm ---
params.panel_mhc       = null        // MHCflurry presentation table for the candidate panel
params.panel_alleles   = null        // peptide/allele table -> PREDICT_MHCFLURRY builds panel_mhc
params.panel_prime     = null        // PRIME output covering the panel (supplied; see header)
params.bg_mhc          = null        // background MHCflurry table(s), glob or file (1..N)
params.bg_prime        = null        // background PRIME output
params.iedb            = null        // IEDB T-cell assay export (the labels)
params.allele          = null        // the single allele the IEDB arm calibrates on
params.mhc_col         = 'presentation_percentile'  // SAME column in bg and panel
params.prime_col       = null        // default: derived from --allele (%Rank_A1101)
params.prime_binding_col = null      // default: derived from --allele (%RankBinding_A1101)
params.prime_table     = null        // PRIME table for the heatmap; default: --prime or --panel_prime
params.binding_max     = 2.0         // binder-match the background on %RankBinding
params.conflict        = 'positive'  // IEDB peptides with both pos and neg assays
params.q_max           = 0.01        // gate: group-FDR q
params.self_min        = null        // gate: minimum distance to self
params.floor           = 1e-3        // clip before log10

// --- tesla arm ---
params.tesla           = null        // TESLA mmc4.xlsx (or TSV); 1..N
params.prime           = null        // PRIME output covering the TESLA peptides
params.tesla_cols      = 'FOREIGNNESS AGRETOPICITY BINDING_STABILITY TUMOR_ABUNDANCE'
params.pipeline_cols   = 'presentation_percentile prime_rank self_distance atlas_distance_classI'
params.log_cols        = 'TUMOR_ABUNDANCE presentation_percentile prime_rank'
params.folds           = 5

// --- evidence ---
params.secondary_anchors = false     // also treat P1/P3 as anchors (more conservative)
params.chunk           = 4000000     // proteome scan chunk (both distance scans)
params.class1_maxlen   = 14          // Atlas: length cutoff when the release has no class column

// --- plots / entries ---
params.run_plots       = null        // default on; set false to skip the figures
params.self_distance   = null        // -entry PLOTS: existing self_distance.tsv
params.positives       = null        // PRIME heatmap: file(s) listing validated
                                     // positive peptides, one sequence per line
params.restriction_map = null        // PRIME heatmap: peptide -> restricting allele
params.rank_col        = '%Rank_bestAllele'   // see plot_PRIME_heatmap.py on best-of-N
params.foreignness_table = null      // ranked table carrying foreignness + dissimilarity
params.atlas_hits      = null        // peptides FOUND in the Atlas (summary heatmaps)
params.top             = null        // dumbbell: show only the top N by self distance

params.outdir          = 'results_module5'
params.dry_run         = false       // input prep only: no MHCflurry models, no fitting

// script names (params so they can be corrected without touching processes)
params.fetch_atlas_script   = 'fetch_hla_ligand_atlas.py'
params.mhcflurry_script     = 'new_mhcflurry_run.py'
params.self_distance_script = 'nearest_self_distance.py'
params.atlas_distance_script = 'ligand_atlas_distance.py'
params.anchor_script        = 'anchor_aware_mismatch.py'
params.gates_script         = 'merge_panel_tables.py'
params.joint_llr_script     = 'joint_llr_calibration.py'
params.tesla_scores_script  = 'merge_tesla_inputs.py'
params.tesla_calib_script   = 'tesla_calibration.py'
params.plot_dumbbell_script = 'plot_self_distance_dumbell.py'
params.plot_prime_script    = 'plot_PRIME_heatmap.py'
params.plot_heatmaps_script = 'module5_summary_heatmaps.py'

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

// PRIME names its per-allele columns after the allele with the punctuation stripped:
// HLA-A*11:01 -> %Rank_A1101. Derived here so --allele alone is enough.
def primeTag(String allele) {
    return allele?.toUpperCase()?.replace('HLA-', '')?.replace('*', '')?.replace(':', '')
}

// ============================================================================ processes

process FETCH_ATLAS {
    tag "${params.atlas_release}"
    // cached across runs: the release is immutable, and the download is ~100 MB
    storeDir "${params.outdir}/reference"
    output:
    path 'hla_ligand_atlas.tsv', emit: atlas
    path 'atlas_fetch.summary',  emit: sm
    shell:
    '''
    set -euo pipefail
    echo "[atlas] fetching HLA Ligand Atlas release !{params.atlas_release} ..."
    python3 "$(command -v !{params.fetch_atlas_script})" \
        --release "!{params.atlas_release}" --out hla_ligand_atlas.tsv
    NL=$(( $(wc -l < hla_ligand_atlas.tsv) - 1 ))
    echo "FETCH_ATLAS [script=!{params.fetch_atlas_script}]: release !{params.atlas_release}, ${NL} ligands" \
        | tee atlas_fetch.summary
    '''
    stub:
    """
    printf 'peptide_sequence\\thla_class\\thla_allele\\n'            > hla_ligand_atlas.tsv
    printf 'KYKDRTNILL\\tHLA-I\\tHLA-A*02:01\\n'                     >> hla_ligand_atlas.tsv
    printf 'SLLQHLIGL\\tHLA-I\\tHLA-A*02:01\\n'                      >> hla_ligand_atlas.tsv
    printf 'NLVPMVATVQGQNLKYQ\\tHLA-II\\tHLA-DRB1*15:01\\n'          >> hla_ligand_atlas.tsv
    echo "FETCH_ATLAS [script=${params.fetch_atlas_script}]: release ${params.atlas_release}, 3 ligands" > atlas_fetch.summary
    """
}

process PREDICT_MHCFLURRY {
    tag "${pep_alleles.simpleName}"
    publishDir "${params.outdir}/predictions", mode: 'copy', pattern: 'panel_mhcflurry.tsv'
    publishDir "${params.outdir}/predictions", mode: 'copy', pattern: '*.summary'
    input:
    path pep_alleles
    output:
    path 'panel_mhcflurry.tsv', emit: mhc
    path '*.summary',           emit: sm
    shell:
    '''
    set -euo pipefail
    echo "[mhcflurry] presentation per single-allele genotype ..."
    SCRIPT="$(command -v !{params.mhcflurry_script})"
    if [ "!{params.dry_run}" = "true" ]; then
        python3 "$SCRIPT" --input "!{pep_alleles}" --dry-run 2>&1 | tee panel_mhcflurry.tsv
        echo "DRY_RUN MHCflurry_presentation [script=!{params.mhcflurry_script}]" | tee mhcflurry.summary
    else
        python3 "$SCRIPT" --input "!{pep_alleles}" --out panel_mhcflurry.tsv
        NP=$(( $(wc -l < panel_mhcflurry.tsv) - 1 ))
        echo "MHCflurry_presentation [script=!{params.mhcflurry_script}]: ${NP} rows (per-allele genotype)" \
            | tee mhcflurry.summary
    fi
    '''
    stub:
    """
    printf 'peptide\\tallele\\taffinity\\taffinity_percentile\\tprocessing_score\\tpresentation_score\\tpresentation_percentile\\n' > panel_mhcflurry.tsv
    printf 'KYKDRTNILF\\tHLA-A*11:01\\t45.2\\t0.30\\t0.81\\t0.93\\t0.21\\n'   >> panel_mhcflurry.tsv
    printf 'SLLQHLIGLK\\tHLA-A*11:01\\t780.0\\t1.50\\t0.42\\t0.55\\t1.80\\n'  >> panel_mhcflurry.tsv
    printf 'GILGFVFTLK\\tHLA-A*11:01\\t22000.0\\t45.0\\t0.10\\t0.05\\t38.00\\n' >> panel_mhcflurry.tsv
    echo "MHCflurry_presentation [script=${params.mhcflurry_script}]: 3 rows (per-allele genotype)" > mhcflurry.summary
    """
}

process SELF_DISTANCE {
    tag "${peptides.simpleName}"
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: 'self_distance_*.tsv'
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: '*.png'
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: '*.summary'
    input:
    path peptides
    path proteome
    output:
    path 'self_distance_*.tsv', emit: dist
    path '*.png',               emit: fig, optional: true
    path '*.summary',           emit: sm
    shell:
    '''
    set -euo pipefail
    base=$(basename "!{peptides}" | sed 's/\\.[^.]*$//')
    echo "[self] exhaustive BLOSUM62 proteome scan for ${base} ..."
    python3 "$(command -v !{params.self_distance_script})" \
        --peptide-file "!{peptides}" --proteome "!{proteome}" \
        --out "self_distance_${base}.tsv" --plot "self_distance_${base}.png" \
        --chunk !{params.chunk}
    NP=$(( $(wc -l < "self_distance_${base}.tsv") - 1 ))
    NX=$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="is_exact_self_match") c=i; next}
                      c && tolower($c)=="true" {n++} END{print n+0}' "self_distance_${base}.tsv")
    echo "SELF_DISTANCE [script=!{params.self_distance_script}]: ${NP} peptides, ${NX} exact self match(es) (${base})" \
        | tee "self_distance_${base}.summary"
    '''
    stub:
    """
    base=\$(basename "${peptides}" | sed 's/\\.[^.]*\$//')
    printf 'peptide\\tlength\\tnearest_self_peptide\\tnearest_self_protein\\tblosum62_raw\\tblosum62_self\\tblosum62_norm\\tself_distance\\tpct_identity\\thamming_distance\\tis_exact_self_match\\n' > self_distance_\${base}.tsv
    printf 'KYKDRTNILF\\t10\\tKYKDRTNVLF\\tP00001\\t52\\t53\\t0.9811\\t0.0189\\t90.0\\t1\\tFalse\\n' >> self_distance_\${base}.tsv
    printf 'SLLQHLIGLK\\t10\\tSLLQHLIGLK\\tP00002\\t48\\t48\\t1.0\\t0.0\\t100.0\\t0\\tTrue\\n' >> self_distance_\${base}.tsv
    : > self_distance_\${base}.png
    echo "SELF_DISTANCE [script=${params.self_distance_script}]: 2 peptides, 1 exact self match(es) (\${base})" > self_distance_\${base}.summary
    """
}

process ATLAS_DISTANCE {
    tag "${peptides.simpleName}"
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: 'atlas_distance_*.tsv'
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: '*.png'
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: '*.fasta'
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: '*.summary'
    input:
    path peptides
    path atlas
    output:
    path 'atlas_distance_*.tsv', emit: dist
    path '*.png',                emit: fig,   optional: true
    path '*.fasta',              emit: fasta, optional: true
    path '*.summary',            emit: sm
    shell:
    '''
    set -euo pipefail
    base=$(basename "!{peptides}" | sed 's/\\.[^.]*$//')
    echo "[atlas] healthy-presentation scan for ${base} (class I and II tracks kept separate) ..."
    python3 "$(command -v !{params.atlas_distance_script})" \
        --atlas "!{atlas}" --peptide-file "!{peptides}" \
        --out "atlas_distance_${base}.tsv" --plot "atlas_distance_${base}.png" \
        --fasta-out "atlas_${base}.fasta" --class1-maxlen !{params.class1_maxlen}
    NP=$(( $(wc -l < "atlas_distance_${base}.tsv") - 1 ))
    NX=$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="is_exact_match_classI") c=i; next}
                      c && tolower($c)=="true" {n++} END{print n+0}' "atlas_distance_${base}.tsv")
    echo "ATLAS_DISTANCE [script=!{params.atlas_distance_script}]: ${NP} peptides, ${NX} exact class-I ligand match(es) (${base})" \
        | tee "atlas_distance_${base}.summary"
    '''
    stub:
    """
    base=\$(basename "${peptides}" | sed 's/\\.[^.]*\$//')
    printf 'peptide\\tlength\\tnearest_peptide_classI\\tnearest_source_ligand_classI\\tblosum62_norm_classI\\tatlas_distance_classI\\tpct_identity_classI\\thamming_distance_classI\\tis_exact_match_classI\\tanchor_only_mismatch_classI\\tnearest_peptide_classII\\tnearest_source_ligand_classII\\tblosum62_norm_classII\\tatlas_distance_classII\\tpct_identity_classII\\thamming_distance_classII\\tis_exact_match_classII\\tanchor_only_mismatch_classII\\n' > atlas_distance_\${base}.tsv
    printf 'KYKDRTNILF\\t10\\tKYKDRTNILL\\tKYKDRTNILL\\t0.8868\\t0.1132\\t90.0\\t1\\tFalse\\tTrue\\tATVQGQNLKY\\tNLVPMVATVQGQNLKYQ\\t0.0189\\t0.9811\\t10.0\\t9\\tFalse\\tFalse\\n' >> atlas_distance_\${base}.tsv
    printf 'SLLQHLIGLK\\t10\\tSLLQHLIGLV\\tSLLQHLIGLV\\t0.8542\\t0.1458\\t90.0\\t1\\tFalse\\tTrue\\tNLVPMVATVQ\\tNLVPMVATVQGQNLKYQ\\t0.0625\\t0.9375\\t10.0\\t9\\tFalse\\tFalse\\n' >> atlas_distance_\${base}.tsv
    : > atlas_distance_\${base}_classI.png
    : > atlas_distance_\${base}_classII.png
    : > atlas_\${base}.fasta
    echo "ATLAS_DISTANCE [script=${params.atlas_distance_script}]: 2 peptides, 0 exact class-I ligand match(es) (\${base})" > atlas_distance_\${base}.summary
    """
}

process COMBINE_TABLES {
    tag "${table_name}"
    publishDir "${params.outdir}/distances", mode: 'copy', pattern: '*.tsv'
    input:
    tuple val(table_name), path('part_*.tsv')
    output:
    tuple val(table_name), path("${table_name}.tsv"), emit: combined
    shell:
    '''
    set -euo pipefail
    awk 'FNR==1 && NR!=1 {next} {print}' part_*.tsv > "!{table_name}.tsv"
    '''
    stub:
    """
    awk 'FNR==1 && NR!=1 {next} {print}' part_*.tsv > "${table_name}.tsv"
    """
}

process ANCHOR_MISMATCH {
    tag "${axis}"
    publishDir "${params.outdir}/anchor", mode: 'copy'
    input:
    tuple val(axis), path(table)
    output:
    path "anchor_mismatch_${axis}.tsv", emit: anchor
    path "anchor_mismatch_${axis}.png", emit: fig, optional: true
    path "${axis}_anchor.summary",      emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    SEC=""; [ "!{params.secondary_anchors}" = "true" ] && SEC="--secondary-anchors"
    echo "[anchor] splitting mismatches vs the nearest !{axis} neighbour into anchor / TCR-facing ..."
    python3 "$(command -v !{params.anchor_script})" \
        --table "!{table}" $SEC \
        --out "anchor_mismatch_!{axis}.tsv" --plot "anchor_mismatch_!{axis}.png"
    NH=$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="crossreactivity_risk") c=i; next}
                      c && $c=="HIGH" {n++} END{print n+0}' "anchor_mismatch_!{axis}.tsv")
    NP=$(( $(wc -l < "anchor_mismatch_!{axis}.tsv") - 1 ))
    echo "ANCHOR_MISMATCH !{axis} [script=!{params.anchor_script}]: ${NP} rows, ${NH} HIGH cross-reactivity risk" \
        | tee "!{axis}_anchor.summary"
    '''
    stub:
    """
    printf 'peptide\\tnearest\\tlength\\tn_mismatch\\tn_anchor_mismatch\\tn_tcr_facing_mismatch\\tanchor_mismatch_pos\\ttcr_facing_mismatch_pos\\tpct_identity\\tmismatch_pattern\\tanchor_map\\tcrossreactivity_risk\\n' > anchor_mismatch_${axis}.tsv
    printf 'KYKDRTNILF\\tKYKDRTNVLF\\t10\\t1\\t0\\t1\\t\\t8\\t90.0\\t.......x..\\t-A.......A\\tHIGH\\n' >> anchor_mismatch_${axis}.tsv
    : > anchor_mismatch_${axis}.png
    echo "ANCHOR_MISMATCH ${axis} [script=${params.anchor_script}]: 1 rows, 1 HIGH cross-reactivity risk" > ${axis}_anchor.summary
    """
}

process BUILD_GATES {
    tag "gates"
    publishDir "${params.outdir}/gates", mode: 'copy'
    input:
    path self_distance
    path atlas_distance
    path panel_mhc
    path group_fdr
    output:
    path 'panel_gates.tsv', emit: gates
    path 'gates.summary',   emit: sm
    shell:
    '''
    set -euo pipefail
    QF=""; [ "!{group_fdr}" != "NO_GROUP_FDR" ] && QF="--group-fdr !{group_fdr}"
    echo "[gates] building the hard-gate table (q, exact self, exact/anchor-only Atlas, allele) ..."
    python3 "$(command -v !{params.gates_script})" \
        --self-distance "!{self_distance}" --atlas-distance "!{atlas_distance}" \
        --panel-mhc "!{panel_mhc}" $QF --out panel_gates.tsv
    NP=$(( $(wc -l < panel_gates.tsv) - 1 ))
    echo "BUILD_GATES [script=!{params.gates_script}]: ${NP} peptides gated on $( [ -n "$QF" ] && echo 'q + ' )self/Atlas flags" \
        | tee gates.summary
    '''
    stub:
    """
    printf 'peptide\\tq_value\\tself_distance\\texact_self\\texact_atlas\\tanchor_only_atlas\\trestricting_allele\\n' > panel_gates.tsv
    printf 'KYKDRTNILF\\t0.004\\t0.1400\\tFalse\\tFalse\\tTrue\\tHLA-A*11:01\\n'  >> panel_gates.tsv
    printf 'SLLQHLIGLK\\t0.002\\t0.0000\\tTrue\\tFalse\\tFalse\\tHLA-A*11:01\\n'  >> panel_gates.tsv
    echo "BUILD_GATES [script=${params.gates_script}]: 2 peptides gated on q + self/Atlas flags" > gates.summary
    """
}

process CALIBRATE_JOINT_LLR {
    tag "${params.allele}"
    publishDir "${params.outdir}/calibration", mode: 'copy'
    input:
    path 'bg_mhc_*.tsv'
    path bg_prime
    path iedb
    path panel_mhc
    path panel_prime
    path gates
    output:
    path 'joint_llr.tsv',    emit: llr
    path 'joint_llr.png',    emit: fig, optional: true
    path 'joint_llr.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    GATES=""; [ "!{gates}" != "NO_GATES" ] && GATES="--gates !{gates}"
    SELFMIN=""; [ "!{params.self_min ?: ''}" != "" ] && SELFMIN="--self-min !{params.self_min}"
    # PRIME names its per-allele columns after the allele: HLA-A*11:01 -> %Rank_A1101
    TAG=$(echo "!{params.allele}" | sed 's/^HLA-//; s/[*:]//g')
    PC="!{params.prime_col ?: ''}";         [ -z "$PC" ]  && PC="%Rank_${TAG}"
    PBC="!{params.prime_binding_col ?: ''}"; [ -z "$PBC" ] && PBC="%RankBinding_${TAG}"
    echo "[calibrate] joint logistic fit (log MHCflurry % + log PRIME %Rank) on IEDB labels ..."
    python3 "$(command -v !{params.joint_llr_script})" \
        --bg-mhc bg_mhc_*.tsv --bg-prime "!{bg_prime}" --iedb "!{iedb}" \
        --panel-mhc "!{panel_mhc}" --panel-prime "!{panel_prime}" \
        --mhc-col "!{params.mhc_col}" \
        --prime-col "$PC" --prime-binding-col "$PBC" \
        --binding-max !{params.binding_max} --allele "!{params.allele}" \
        --conflict !{params.conflict} --q-max !{params.q_max} --floor !{params.floor} \
        $SELFMIN $GATES --out joint_llr.tsv --plot joint_llr.png
    NP=$(( $(wc -l < joint_llr.tsv) - 1 ))
    NG=$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="gate_pass") c=i; next}
                      c && tolower($c)=="true" {n++} END{print n+0}' joint_llr.tsv)
    echo "CALIBRATE_JOINT_LLR [script=!{params.joint_llr_script}]: ${NP} candidates, ${NG} pass the gates (allele !{params.allele})" \
        | tee joint_llr.summary
    '''
    stub:
    """
    printf 'peptide\\t${params.mhc_col}\\tLLR_joint\\todds_multiplier\\tpost_prob_at_prior\\tgate_pass\\tgate_reason\\n' > joint_llr.tsv
    printf 'KYKDRTNILF\\t0.21\\t1.842\\t6.310\\t0.391\\tTrue\\t\\n'                              >> joint_llr.tsv
    printf 'SLLQHLIGLK\\t1.80\\t0.214\\t1.239\\t0.113\\tFalse\\texact self match\\n'             >> joint_llr.tsv
    printf 'GILGFVFTLK\\t38.00\\t0.000\\t1.000\\t0.095\\tTrue\\tABSTAIN (not ${params.allele})\\n' >> joint_llr.tsv
    : > joint_llr.png
    echo "CALIBRATE_JOINT_LLR [script=${params.joint_llr_script}]: 3 candidates, 2 pass the gates (allele ${params.allele})" > joint_llr.summary
    """
}

process BUILD_TESLA_SCORES {
    tag "tesla_scores"
    publishDir "${params.outdir}/calibration", mode: 'copy'
    input:
    path tesla
    path prime
    path panel_mhc
    path self_distance
    path atlas_distance
    output:
    path 'my_scores.tsv',        emit: scores
    path 'tesla_scores.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    echo "[tesla] joining pipeline evidence onto the TESLA peptide x allele key ..."
    python3 "$(command -v !{params.tesla_scores_script})" \
        --tesla "!{tesla}" --prime "!{prime}" --mhcflurry "!{panel_mhc}" \
        --self-distance "!{self_distance}" --atlas-distance "!{atlas_distance}" \
        --out my_scores.tsv
    NP=$(( $(wc -l < my_scores.tsv) - 1 ))
    echo "BUILD_TESLA_SCORES [script=!{params.tesla_scores_script}]: ${NP} peptide x allele rows" \
        | tee tesla_scores.summary
    '''
    stub:
    """
    printf 'peptide\\tMHC\\tpresentation_percentile\\taffinity\\tprime_rank\\tprime_rankbinding\\tself_distance\\tpct_identity\\tatlas_distance_classI\\n' > my_scores.tsv
    printf 'KYKDRTNILF\\tA*11:01\\t0.21\\t45.2\\t0.40\\t0.30\\t0.1400\\t90.0\\t0.0600\\n' >> my_scores.tsv
    printf 'SLLQHLIGLK\\tA*11:01\\t1.80\\t780.0\\t2.10\\t1.60\\t0.0000\\t100.0\\t0.0900\\n' >> my_scores.tsv
    echo "BUILD_TESLA_SCORES [script=${params.tesla_scores_script}]: 2 peptide x allele rows" > tesla_scores.summary
    """
}

process CALIBRATE_TESLA {
    tag "tesla"
    publishDir "${params.outdir}/calibration", mode: 'copy'
    input:
    path tesla
    path scores
    output:
    path 'tesla_llr.tsv',     emit: llr
    path 'tesla_metrics.tsv', emit: metrics
    path 'tesla_calibration.png', emit: fig, optional: true
    path 'tesla_llr.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    echo "[calibrate] TESLA arm: patient-grouped CV, PR-AUC beside ROC-AUC ..."
    python3 "$(command -v !{params.tesla_calib_script})" \
        --tesla "!{tesla}" --scores "!{scores}" \
        --tesla-cols !{params.tesla_cols} \
        --pipeline-cols !{params.pipeline_cols} \
        --log-cols !{params.log_cols} \
        --folds !{params.folds} \
        --out tesla_llr.tsv --metrics-out tesla_metrics.tsv --plot tesla_calibration.png
    NP=$(( $(wc -l < tesla_llr.tsv) - 1 ))
    BEST=$(awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="name")n=i; if($i=="pr_auc")p=i} next}
                        {if($p+0>m){m=$p+0; b=$n}} END{print b" (PR-AUC "m")"}' tesla_metrics.tsv)
    echo "CALIBRATE_TESLA [script=!{params.tesla_calib_script}]: ${NP} pMHC scored, best feature set ${BEST}" \
        | tee tesla_llr.summary
    '''
    stub:
    """
    printf 'PMHC\\tpeptide\\tMHC\\tPATIENT_ID\\tPEP_LEN\\ty\\tLLR\\toof_prob\\n' > tesla_llr.tsv
    printf 'A1101_1\\tKYKDRTNILF\\tA*11:01\\tP1\\t10\\t1\\t1.740\\t0.310\\n'     >> tesla_llr.tsv
    printf 'A1101_2\\tSLLQHLIGLK\\tA*11:01\\tP2\\t10\\t0\\t-0.820\\t0.040\\n'    >> tesla_llr.tsv
    printf 'name\\tn\\tn_pos\\troc_auc\\tpr_auc\\tfolds\\n'                       > tesla_metrics.tsv
    printf 'tesla\\t2\\t1\\t0.720\\t0.310\\t5\\n'                                >> tesla_metrics.tsv
    printf 'pipeline\\t2\\t1\\t0.650\\t0.240\\t5\\n'                             >> tesla_metrics.tsv
    printf 'combined\\t2\\t1\\t0.780\\t0.420\\t5\\n'                             >> tesla_metrics.tsv
    : > tesla_calibration.png
    echo "CALIBRATE_TESLA [script=${params.tesla_calib_script}]: 2 pMHC scored, best feature set combined (PR-AUC 0.42)" > tesla_llr.summary
    """
}

process PLOT_SELF_DUMBBELL {
    tag "dumbbell"
    publishDir "${params.outdir}/plots", mode: 'copy'
    input:
    path self_distance
    output:
    path 'fig_self_distance_dumbbell.png', emit: fig
    path 'dumbbell.summary',               emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    TOP=""; [ "!{params.top ?: ''}" != "" ] && TOP="--top !{params.top}"
    python3 "$(command -v !{params.plot_dumbbell_script})" \
        --table "!{self_distance}" $TOP --out fig_self_distance_dumbbell.png
    echo "Plot self-distance dumbbell: candidate vs nearest self, gap = self distance" \
        | tee dumbbell.summary
    '''
    stub:
    """
    : > fig_self_distance_dumbbell.png
    echo "Plot self-distance dumbbell: candidate vs nearest self, gap = self distance" > dumbbell.summary
    """
}

process PLOT_PRIME_HEATMAP {
    tag "prime"
    publishDir "${params.outdir}/plots", mode: 'copy'
    input:
    path prime
    path 'positives_*.txt'
    path restriction_map
    output:
    path 'fig_prime_heatmap.png', emit: fig
    path 'prime_heatmap.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    # --positives takes peptide SEQUENCES, not a file: expand the supplied list(s) here.
    POS=$(cat positives_*.txt | tr -d '\\r' | awk 'NF {print toupper($1)}' | sort -u | tr '\\n' ' ')
    [ -n "${POS// /}" ] || { echo "[prime] no positives given" >&2; exit 1; }
    RM=""
    if [ "!{restriction_map}" != "NO_RESTRICTION_MAP" ]; then
        # the script strips only * and : when matching an allele to PRIME's %Rank_A1101
        # columns, so a leading HLA- would match nothing and silently empty the figure
        sed 's/HLA-//g' "!{restriction_map}" > restriction_map_norm.tsv
        RM="--restriction-map restriction_map_norm.tsv"
    fi
    python3 "$(command -v !{params.plot_prime_script})" \
        --prime "!{prime}" --positives $POS \
        --rank-col "!{params.rank_col}" $RM --out fig_prime_heatmap.png
    if [ -n "$RM" ]; then
        NOTE="ranked on the restricting allele"
    else
        NOTE="ranked on !{params.rank_col} -- a best-of-N column unless --restriction_map is given"
    fi
    echo "Plot PRIME heatmap: peptide x allele %Rank, ${NOTE}" | tee prime_heatmap.summary
    '''
    stub:
    """
    : > fig_prime_heatmap.png
    echo "Plot PRIME heatmap: peptide x allele %Rank, ranked on ${params.rank_col} (stub)" > prime_heatmap.summary
    """
}

process PLOT_SUMMARY_HEATMAPS {
    tag "summary_heatmaps"
    publishDir "${params.outdir}/plots", mode: 'copy'
    input:
    path ranked
    path atlas_hits
    output:
    path 'module5_figs',           emit: fig
    path 'summary_heatmaps.summary', emit: sm
    shell:
    '''
    set -euo pipefail
    export MPLBACKEND=Agg
    HITS=""; [ "!{atlas_hits}" != "NO_ATLAS_HITS" ] && HITS="--atlas-hits !{atlas_hits}"
    python3 "$(command -v !{params.plot_heatmaps_script})" \
        --table "!{ranked}" --outdir module5_figs $HITS
    NF=$(find module5_figs -type f -name '*.png' | wc -l)
    echo "Plot summary heatmaps: ${NF} ranked column heatmap(s) (foreignness NA drawn hatched, not zero)" \
        | tee summary_heatmaps.summary
    '''
    stub:
    """
    mkdir -p module5_figs
    : > module5_figs/fig_foreignness.png
    : > module5_figs/fig_dissimilarity.png
    : > module5_figs/fig_ligand_atlas.png
    echo "Plot summary heatmaps: 3 ranked column heatmap(s) (foreignness NA drawn hatched, not zero)" > summary_heatmaps.summary
    """
}

// ============================================================================ sub-workflows

// evidence: the two distance scans, fanned out per peptide file and fanned back in
workflow EVIDENCE {
    take:
    peptides_ch
    proteome
    atlas
    main:
    sd = SELF_DISTANCE(peptides_ch, proteome)
    ad = ATLAS_DISTANCE(peptides_ch, atlas)
    comb = COMBINE_TABLES(
        sd.dist.collect().map { f -> ['self_distance', f] }
          .mix(ad.dist.collect().map { f -> ['atlas_distance', f] })
    )
    by_name = comb.combined.branch {
        self_tbl:  it[0] == 'self_distance'
        atlas_tbl: it[0] == 'atlas_distance'
    }
    emit:
    self_tbl  = by_name.self_tbl.map  { it[1] }
    atlas_tbl = by_name.atlas_tbl.map { it[1] }
    sm        = sd.sm.mix(ad.sm)
}

// anchor-aware mismatch, one instance per distance axis (the script auto-detects the
// nearest-neighbour column, so the same process serves both)
workflow ANCHOR_ARM {
    take:
    self_tbl
    atlas_tbl
    main:
    am = ANCHOR_MISMATCH(
        self_tbl.map  { t -> ['self',  t] }
          .mix(atlas_tbl.map { t -> ['atlas', t] })
    )
    emit:
    anchor_sm = am.sm
}

// figures: the dumbbell always, the PRIME heatmap and the antigen.garnish heatmaps only
// when their (externally supplied) inputs are given
workflow PLOT_ARM_5 {
    take:
    self_tbl
    main:
    db = PLOT_SELF_DUMBBELL(self_tbl)
    sm = db.sm

    def primeTbl = params.prime_table ?: params.prime ?: params.panel_prime
    if (primeTbl && params.positives) {
        rmap = params.restriction_map ? file(params.restriction_map, checkIfExists: true)
                                      : file("${projectDir}/assets/NO_RESTRICTION_MAP")
        ph = PLOT_PRIME_HEATMAP(
            file(primeTbl, checkIfExists: true),
            Channel.fromPath(params.positives, checkIfExists: true).collect(),
            rmap)
        sm = sm.mix(ph.sm)
    }
    if (params.foreignness_table) {
        hits = params.atlas_hits ? file(params.atlas_hits, checkIfExists: true)
                                 : file("${projectDir}/assets/NO_ATLAS_HITS")
        sh_ = PLOT_SUMMARY_HEATMAPS(file(params.foreignness_table, checkIfExists: true), hits)
        sm = sm.mix(sh_.sm)
    }
    emit:
    plots_sm = sm
}

// entry: re-run only the figures on an existing self_distance table
workflow PLOTS {
    if (!params.self_distance && !params.peptides) {
        error "PLOTS entry needs --self_distance <self_distance.tsv>"
    }
    pin = Channel.fromPath(params.self_distance ?: params.peptides, checkIfExists: true)
    PLOT_ARM_5(pin)
}

// ============================================================================ main
workflow {

    def calib = params.calibration?.toString()?.toLowerCase()

    // ---- validation (plain Groovy, as in Module_3) ----
    if (!params.peptides) { error "Missing --peptides (glob or file of candidate peptides)" }
    if (!params.proteome) { error "Missing --proteome (reviewed human proteome FASTA, no TrEMBL)" }
    if (!params.atlas && !params.fetch_atlas) {
        error "Missing --atlas (HLA Ligand Atlas release TSV); or pass --fetch_atlas to download it"
    }
    if (params.atlas && params.fetch_atlas) {
        error "--atlas and --fetch_atlas are mutually exclusive: supply the release or fetch it, not both"
    }
    if (!(calib in ['iedb', 'tesla'])) {
        error "--calibration must be iedb or tesla (got '${params.calibration}')"
    }
    if (!params.panel_mhc && !params.panel_alleles) {
        error "Missing --panel_mhc (MHCflurry presentation table) or --panel_alleles " +
              "(peptide/allele table to predict it from)"
    }
    if (params.panel_mhc && params.panel_alleles) {
        error "--panel_mhc and --panel_alleles are mutually exclusive: supply the predictions or predict them"
    }

    if (calib == 'iedb') {
        ['bg_mhc', 'bg_prime', 'iedb', 'panel_prime', 'allele'].each { k ->
            if (!params[k]) { error "--calibration iedb needs --${k}" }
        }
        // run-level invariant: the SAME MHCflurry column in background and panel. The
        // script refuses to mix them; checking the headers here fails before any task runs.
        if (params.panel_mhc) {
            def hdr = file(params.panel_mhc, checkIfExists: true)
                        .withReader { it.readLine() }.split(/[\t,]/).collect { it.trim() }
            if (!(params.mhc_col in hdr)) {
                error "--panel_mhc has no '${params.mhc_col}' column (has: ${hdr.join(', ')}). " +
                      "--mhc_col must name the same column in the background and panel tables."
            }
        }
        def bgFiles = file(params.bg_mhc)
        (bgFiles instanceof List ? bgFiles : [bgFiles]).each { f ->
            def hdr = f.withReader { it.readLine() }.split(/[\t,]/).collect { it.trim() }
            if (!(params.mhc_col in hdr)) {
                error "--bg_mhc file ${f.name} has no '${params.mhc_col}' column (has: ${hdr.join(', ')}). " +
                      "Background and panel must use the same MHCflurry output column."
            }
        }
    } else {
        if (!params.tesla) { error "--calibration tesla needs --tesla (TESLA mmc4.xlsx or TSV)" }
        if (!params.prime) { error "--calibration tesla needs --prime (PRIME output for the TESLA peptides)" }
        if (params.allele) {
            error "--allele applies to the IEDB arm only: the TESLA arm is multi-allelic and " +
                  "its scores are allele-normalised, so it is fitted across alleles at once. " +
                  "Drop --allele, or use --calibration iedb."
        }
    }

    def runPlots = (params.run_plots != null) ? (params.run_plots as boolean) : true

    println """
    ===========================================================================
     Module_5  |  Immunogenicity (calibrated log-odds)
     calibration : ${calib}${calib == 'iedb' ? "  (allele ${params.allele}, --mhc-col ${params.mhc_col}, PRIME ${params.prime_col ?: '%Rank_' + primeTag(params.allele as String)})" : '  (multi-allelic, patient-grouped CV)'}
     atlas       : ${params.fetch_atlas ? "fetch release ${params.atlas_release}" : params.atlas}
     panel MHC   : ${params.panel_mhc ?: "predict from ${params.panel_alleles}"}
     q gate      : ${params.group_fdr ? "q <= ${params.q_max} (${params.group_fdr})" : 'none (no --group_fdr)'}
     plots       : ${runPlots ? 'yes' : 'no'}
    ===========================================================================
    """.stripIndent()

    int total      = 4 + (runPlots ? 1 : 0)
    int idxEvid    = 1
    int idxAnchor  = 2
    int idxGates   = 3
    int idxCalib   = 4
    int idxPlots   = total

    // ---- inputs ----
    peptides_ch = Channel.fromPath(params.peptides, checkIfExists: true)
    proteome    = file(params.proteome, checkIfExists: true)
    // .first() turns the single-item output into a value channel, so one Atlas/panel
    // table feeds every peptide-file task instead of being consumed by the first one
    atlas       = params.fetch_atlas ? FETCH_ATLAS().atlas.first()
                                     : file(params.atlas, checkIfExists: true)

    panel_mhc = params.panel_mhc
        ? Channel.value(file(params.panel_mhc, checkIfExists: true))
        : PREDICT_MHCFLURRY(file(params.panel_alleles, checkIfExists: true)).mhc.first()

    // ---- evidence ----
    ev = EVIDENCE(peptides_ch, proteome, atlas)
    ev.sm.collect().subscribe { l ->
        stageBar(idxEvid, total, 'Distance scans (self proteome + HLA Ligand Atlas)', "${l.size()} scan(s)")
    }

    an = ANCHOR_ARM(ev.self_tbl, ev.atlas_tbl)
    an.anchor_sm.collect().subscribe { l ->
        stageBar(idxAnchor, total, 'Anchor-aware mismatch (anchor vs TCR-facing)', "${l.size()} axis table(s)")
    }

    // ---- calibration arm ----
    if (calib == 'iedb') {
        qf = params.group_fdr ? file(params.group_fdr, checkIfExists: true)
                              : file("${projectDir}/assets/NO_GROUP_FDR")
        gt = BUILD_GATES(ev.self_tbl, ev.atlas_tbl, panel_mhc, qf)
        gt.sm.collect().subscribe { l -> stageBar(idxGates, total, 'Gate table', 'panel_gates.tsv') }

        if (!params.dry_run) {
            cal = CALIBRATE_JOINT_LLR(
                Channel.fromPath(params.bg_mhc, checkIfExists: true).collect(),
                file(params.bg_prime, checkIfExists: true),
                file(params.iedb, checkIfExists: true),
                panel_mhc,
                file(params.panel_prime, checkIfExists: true),
                gt.gates)
            cal.sm.collect().subscribe { l ->
                stageBar(idxCalib, total, "Joint LLR calibration (IEDB, ${params.allele})", 'joint_llr.tsv')
            }
        }
    } else {
        tesla = file(params.tesla, checkIfExists: true)
        ts = BUILD_TESLA_SCORES(tesla, file(params.prime, checkIfExists: true),
                                panel_mhc, ev.self_tbl, ev.atlas_tbl)
        ts.sm.collect().subscribe { l -> stageBar(idxGates, total, 'TESLA score table', 'my_scores.tsv') }

        if (!params.dry_run) {
            cal = CALIBRATE_TESLA(tesla, ts.scores)
            cal.sm.collect().subscribe { l ->
                stageBar(idxCalib, total, 'TESLA calibration (patient-grouped CV)', 'tesla_llr.tsv + metrics')
            }
        }
    }

    // ---- figures ----
    if (runPlots && !params.dry_run) {
        arm = PLOT_ARM_5(ev.self_tbl)
        arm.plots_sm.collect().subscribe { l ->
            stageBar(idxPlots, total, 'Figures', "${l.size()} plot job(s)")
        }
    }

    workflow.onComplete = {
        if (workflow.success) println "  ${renderBar(total, total)}"
        println ''
        println (workflow.success
            ? "  Module_5 complete  ->  ${params.outdir}/  (status: OK)\n" +
              "  Headline output: ${params.outdir}/calibration/" +
              (calib == 'iedb' ? 'joint_llr.tsv' : 'tesla_llr.tsv') +
              "  -- log-odds shifts, i.e. evidence weights, not probabilities to quote."
            : "  Module_5 FAILED  (see .nextflow.log)")
    }
}
