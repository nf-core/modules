// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_SUBSEQ {
    tag "${sequences}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        filter_list: Path,
        seqtk_subseq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sequences: file("*.gz"),
    )

    script:
    def args = seqtk_subseq_args ?: ''
    def prefix = output_prefix ?: id
    def ext = "fa"
    if ("${sequences}" ==~ /.+\.fq|.+\.fq.gz|.+\.fastq|.+\.fastq.gz/) {
        ext = "fq"
    }
    """
    seqtk \\
        subseq \\
        ${args} \\
        ${sequences} \\
        ${filter_list} | \\
        gzip --no-name > ${prefix}.${ext}.gz
    """

    stub:
    def prefix = output_prefix ?: id
    def ext = "fa"
    if ("${sequences}" ==~ /.+\.fq|.+\.fq.gz|.+\.fastq|.+\.fastq.gz/) {
        ext = "fq"
    }
    """
    echo "" | gzip > ${prefix}.${ext}.gz
    """
}
