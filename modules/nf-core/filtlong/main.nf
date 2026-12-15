// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FILTLONG {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        shortreads: List<Path>?,
        longreads: Path,
        filtlong_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.fastq.gz"),
        log: file("*.log"),
    )

    script:
    def args = filtlong_args ?: ''
    def prefix = output_prefix ?: id
    def short_reads = !shortreads ? "" : single_end ? "-1 ${shortreads.join(' ')}" : "-1 ${shortreads[0]} -2 ${shortreads[1]}"
    if ("${longreads}" == "${prefix}.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    filtlong \\
        ${short_reads} \\
        ${args} \\
        ${longreads} \\
        2>| >(tee ${prefix}.log >&2) \\
        | gzip -n > ${prefix}.fastq.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fastq.gz
    touch ${prefix}.log
    """
}
