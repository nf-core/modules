// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTQDL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        accession: String,
        fastqdl_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.fastq.gz"),
        runinfo: file("*-run-info.tsv"),
        runmergers: file("*-run-mergers.tsv", optional: true),
    )

    script:
    def args = fastqdl_args ?: ''
    def prefix = output_prefix ?: id
    """
    fastq-dl \\
        ${args} \\
        --prefix ${prefix} \\
        --accession ${accession} \\
        --cpus ${task.cpus} \\
        --outdir .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${accession}.fastq.gz
    echo "" | gzip > ${accession}_1.fastq.gz
    echo "" | gzip > ${accession}_2.fastq.gz
    touch ${prefix}-run-info.tsv
    """
}
