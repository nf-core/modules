// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RUNDBCAN_EASYSUBSTRATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_raw_data: Path,
        input_gff: Path,
        gff_type: String,
        dbcan_db: Path,
        rundbcan_easysubstrate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cazyme_annotation: file("${prefix}_overview.tsv"),
        dbcanhmm_results: file("${prefix}_dbCAN_hmm_results.tsv"),
        dbcansub_results: file("${prefix}_dbCANsub_hmm_results.tsv"),
        dbcandiamond_results: file("${prefix}_diamond.out"),
        cgc_gff: file("${prefix}_cgc.gff"),
        cgc_standard_out: file("${prefix}_cgc_standard_out.tsv"),
        diamond_out_tc: file("${prefix}_diamond.out.tc"),
        diamond_out_tf: file("${prefix}_diamond.out.tf", optional: true),
        diamond_out_peptidase: file("${prefix}_diamond.out.peptidase"),
        diamond_out_sulfatase: file("${prefix}_diamond.out.sulfatase"),
        tf_hmm_results: file("${prefix}_TF_hmm_results.tsv", optional: true),
        stp_hmm_results: file("${prefix}_STP_hmm_results.tsv"),
        total_cgc_info: file("${prefix}_total_cgc_info.tsv"),
        cgc_faa: file("${prefix}_CGC.faa"),
        pul_blast: file("${prefix}_PUL_blast.out"),
        substrate_prediction: file("${prefix}_substrate_prediction.tsv"),
        synteny_pdf: file("${prefix}_synteny_pdf/", type: 'dir', optional: true),
    )

    script:
    def args = rundbcan_easysubstrate_args ?: ''
    prefix = output_prefix ?: id
    """
    # substrate_prediction has no --threads and falls back to os.cpu_count()
    export PYTHON_CPU_COUNT=${task.cpus}

    run_dbcan easy_substrate \\
        --mode protein \\
        --db_dir ${dbcan_db} \\
        --input_raw_data ${input_raw_data} \\
        --output_dir . \\
        --threads ${task.cpus} \\
        --input_gff ${input_gff} \\
        --gff_type ${gff_type} \\
        ${args}

    mv overview.tsv             ${prefix}_overview.tsv
    mv dbCAN_hmm_results.tsv    ${prefix}_dbCAN_hmm_results.tsv
    mv dbCANsub_hmm_results.tsv ${prefix}_dbCANsub_hmm_results.tsv
    mv diamond.out              ${prefix}_diamond.out
    mv cgc.gff                  ${prefix}_cgc.gff
    mv cgc_standard_out.tsv     ${prefix}_cgc_standard_out.tsv
    mv diamond.out.tc           ${prefix}_diamond.out.tc
    mv diamond.out.peptidase    ${prefix}_diamond.out.peptidase
    mv diamond.out.sulfatase    ${prefix}_diamond.out.sulfatase
    mv STP_hmm_results.tsv      ${prefix}_STP_hmm_results.tsv
    mv total_cgc_info.tsv       ${prefix}_total_cgc_info.tsv
    mv CGC.faa                  ${prefix}_CGC.faa
    mv PUL_blast.out            ${prefix}_PUL_blast.out
    mv substrate_prediction.tsv ${prefix}_substrate_prediction.tsv
    mv synteny_pdf/             ${prefix}_synteny_pdf/
    if [ -f diamond.out.tf ]; then
        mv diamond.out.tf       ${prefix}_diamond.out.tf
    fi
    if [ -f TF_hmm_results.tsv ]; then
        mv TF_hmm_results.tsv   ${prefix}_TF_hmm_results.tsv
    fi
    """

    stub:
    def args = rundbcan_easysubstrate_args ?: ''
    prefix = output_prefix ?: id
    def touch_tf_diamond = args.contains('--no-prokaryotic') ? '' : "touch ${prefix}_diamond.out.tf"
    def touch_tf_hmm = args.contains('--fungi') ? "touch ${prefix}_TF_hmm_results.tsv" : ''
    """
    touch ${prefix}_overview.tsv
    touch ${prefix}_dbCAN_hmm_results.tsv
    touch ${prefix}_dbCANsub_hmm_results.tsv
    touch ${prefix}_diamond.out
    touch ${prefix}_cgc.gff
    touch ${prefix}_cgc_standard_out.tsv
    touch ${prefix}_diamond.out.tc
    ${touch_tf_diamond}
    touch ${prefix}_diamond.out.peptidase
    touch ${prefix}_diamond.out.sulfatase
    ${touch_tf_hmm}
    touch ${prefix}_STP_hmm_results.tsv
    touch ${prefix}_total_cgc_info.tsv
    touch ${prefix}_CGC.faa
    touch ${prefix}_PUL_blast.out
    touch ${prefix}_substrate_prediction.tsv
    mkdir -p ${prefix}_synteny_pdf
    """
}
