// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IRESCUE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bed: Path?,
        genome: String,
        irescue_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file("${prefix}", type: 'dir'),
        counts: file("${prefix}/counts", type: 'dir'),
        log: file("${prefix}/irescue.log"),
        tmp: file("${prefix}/tmp", type: 'dir', optional: true)
    )

    script:
    def args = irescue_args ?: ''
    prefix = output_prefix ?: id
    def reference = bed ? "--regions ${bed}" : ''
    def genome_assembly = reference ? '' : "--genome ${genome}"
    """
    mkdir -p ${prefix}

    irescue \\
        --bam ${bam} \\
        ${reference} \\
        ${genome_assembly} \\
        --outdir ${prefix} \\
        --threads ${task.cpus} \\
        ${args} 2>| >(tee -a ${prefix}/irescue.log >&2)
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/counts
    touch \\
        ${prefix}/counts/matrix.mtx \\
        ${prefix}/counts/barcodes.tsv \\
        ${prefix}/counts/features.tsv \\
        ${prefix}/irescue.log
    gzip ${prefix}/counts/*
    """
}
