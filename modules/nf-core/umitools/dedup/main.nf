// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UMITOOLS_DEDUP {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        bai: Path,
        get_output_stats: Boolean,
        umitools_dedup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        log: file("*.log"),
        tsv_edit_distance: file("*edit_distance.tsv", optional: true),
        tsv_per_umi: file("*per_umi.tsv", optional: true),
        tsv_umi_per_position: file("*per_position.tsv", optional: true),
    )

    script:
    def args = umitools_dedup_args ?: ''
    prefix = output_prefix ?: id
    def paired = single_end ? "" : "--paired"
    def stats = get_output_stats ? "--output-stats ${prefix}" : ""
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def seed = (args ==~ /.*--random-seed.*/) ? '' : " --random-seed=100"
    """
    #Prevent matplotlib from using /tmp
    mkdir .tmp && chmod 777 .tmp

    MPLCONFIGDIR=.tmp TMPDIR=.tmp PYTHONHASHSEED=0 umi_tools \\
        dedup \\
        -I ${bam} \\
        -S ${prefix}.bam \\
        -L ${prefix}.log \\
        ${stats} \\
        ${paired} \\
        ${args}${seed}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.log
    touch ${prefix}_edit_distance.tsv
    touch ${prefix}_per_umi.tsv
    touch ${prefix}_per_position.tsv
    """
}
