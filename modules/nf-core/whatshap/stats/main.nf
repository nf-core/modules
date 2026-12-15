// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WHATSHAP_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        include_tsv_output: Boolean,
        include_gtf_output: Boolean,
        inlude_block_output: Boolean,
        whatshap_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv", optional: true),
        gtf: file("${prefix}.gtf", optional: true),
        block: file("${prefix}.txt", optional: true),
        log: file("${prefix}.log"),
    )

    script:
    def args = whatshap_stats_args ?: ''
    prefix = output_prefix ?: id

    def output_tsv = include_tsv_output ? "--tsv ${prefix}.tsv" : ''
    def output_gtf = include_gtf_output ? "--gtf ${prefix}.gtf" : ''
    def output_block = inlude_block_output ? "--block-list ${prefix}.txt" : ''
    """
    whatshap stats \\
        ${args} \\
        ${output_tsv} \\
        ${output_gtf} \\
        ${output_block} \\
        ${vcf} \\
        | tee ${prefix}.log
    """

    stub:
    def args = whatshap_stats_args ?: ''
    prefix = output_prefix ?: id
    def tsv_touch_cmd = include_tsv_output ? "touch ${prefix}.tsv" : ''
    def gtf_touch_cmd = include_gtf_output ? "touch ${prefix}.gtf" : ''
    def block_touch_cmd = inlude_block_output ? "touch ${prefix}.txt" : ''
    def log_touch_cmd = "touch ${prefix}.log"
    """
    echo ${args}

    ${tsv_touch_cmd}
    ${gtf_touch_cmd}
    ${block_touch_cmd}
    ${log_touch_cmd}
    """
}
