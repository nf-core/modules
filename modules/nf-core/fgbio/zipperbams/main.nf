// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_ZIPPERBAMS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mapped_bam: Path,
        unmapped_bam: Path,
        fasta: Path,
        index: Path,
        dict: Path,
        fgbio_zipperbams_args: String?,
        fgbio_zipperbams_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
    )

    script:
    def args = fgbio_zipperbams_args ?: ''
    // fgbio common options
    def args2 = fgbio_zipperbams_args2 ?: ''
    // fgbio tool options
    prefix = output_prefix ?: "${id}_zipped"
    def mem_gb = task.memory ? Math.max(1, task.memory.toGiga() - 1) : 8
    if (!task.memory) {
        log.info('[fgbio ZipperBams] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }
    if ("${unmapped_bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${mapped_bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (!args.contains('--async-io=')) {
        args = "--async-io=true ${args}"
    }
    if (!args.contains('--compression ')) {
        args = "--compression 0 ${args}"
    }
    """
    fgbio -Xmx${mem_gb}g \\
        ${args} \\
        ZipperBams \\
        --unmapped ${unmapped_bam} \\
        --input ${mapped_bam} \\
        --ref ${fasta} \\
        ${args2} \\
        --output ${prefix}.bam
    """

    stub:
    prefix = output_prefix ?: "${id}_zipped"
    if ("${unmapped_bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${mapped_bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    """
}
