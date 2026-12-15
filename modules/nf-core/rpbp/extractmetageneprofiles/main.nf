// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RPBP_EXTRACTMETAGENEPROFILES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        transcript_bed: Path,
        rpbp_extractmetageneprofiles_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metagene: file("${prefix}.csv.gz"),
    )

    script:
    def args = rpbp_extractmetageneprofiles_args ?: ''
    prefix = output_prefix ?: "${id}.metagene"
    """
    extract-metagene-profiles \\
        ${bam} \\
        ${transcript_bed} \\
        ${prefix}.csv.gz \\
        --num-cpus ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.metagene"
    """
    echo "" | gzip > ${prefix}.csv.gz
    """
}
