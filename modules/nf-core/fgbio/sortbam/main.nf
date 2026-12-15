// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_SORTBAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fgbio_sortbam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = fgbio_sortbam_args ?: ''
    def prefix = output_prefix ?: "${id}_sorted"
    def mem_gb = task.memory ? Math.max(1, task.memory.toGiga() - 1) : 8
    if (!task.memory) {
        log.info('[fgbio SortBam] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    fgbio -Xmx${mem_gb}g \\
        --async-io=true \\
        --tmp-dir=. \\
        SortBam \\
        -i ${bam} \\
        ${args} \\
        -o ${prefix}.bam
    """

    stub:
    prefix = output_prefix ?: "${id}_sorted"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    """
}
