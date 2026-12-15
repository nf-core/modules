// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UMITOOLS_GROUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        bai: Path,
        create_bam: Boolean,
        get_group_info: Boolean,
        umitools_group_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        bam: file("${prefix}.bam", optional: true),
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = umitools_group_args ?: ''
    prefix = output_prefix ?: "${id}_grouped"
    def paired = single_end ? "" : "--paired"
    def output_bam = create_bam ? "--output-bam -S ${prefix}.bam" : ""
    def group_info = get_group_info ? "--group-out ${prefix}.tsv" : ""

    if (create_bam && "${bam}" == "${prefix}.bam") {

        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def seed = (args ==~ /.*--random-seed.*/) ? '' : " --random-seed=100"
    """
    PYTHONHASHSEED=0 umi_tools \\
        group \\
        -I ${bam} \\
        ${output_bam} \\
        -L ${prefix}.log \\
        ${group_info} \\
        ${paired} \\
        ${args}${seed}
    """

    stub:
    prefix = output_prefix ?: "${id}_grouped"
    def output_bam = create_bam ? "touch ${prefix}.bam" : ""
    """
    touch ${prefix}.log
    touch ${prefix}.tsv
    ${output_bam}
    """
}
