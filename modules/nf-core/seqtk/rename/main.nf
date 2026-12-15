// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_RENAME {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        seqtk_rename_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sequences: file("*.gz"),
    )

    script:
    def args = seqtk_rename_args ?: ''
    def prefix = output_prefix ?: id
    def extension = "fasta"
    if ("${sequences}" ==~ /.+\.fq|.+\.fq.gz|.+\.fastq|.+\.fastq.gz/) {
        extension = "fastq"
    }
    """
    seqtk \\
        rename \\
        ${args} \\
        ${sequences} \\
        ${prefix} | \\
        gzip -c --no-name > ${prefix}.renamed.${extension}.gz
    """

    stub:
    def prefix = output_prefix ?: id

    def extension = "fasta"
    if ("${sequences}" ==~ /.+\.fq|.+\.fq.gz|.+\.fastq|.+\.fastq.gz/) {
        extension = "fastq"
    }
    """
    echo "" | gzip > ${prefix}.renamed.${extension}.gz
    """
}
