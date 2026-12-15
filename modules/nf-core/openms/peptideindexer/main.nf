// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_PEPTIDEINDEXER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        idxml: Path,
        fasta: Path?,
        openms_peptideindexer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        indexed_idxml: file("*.idXML"),
    )

    script:
    def args = openms_peptideindexer_args ?: ''
    def prefix = output_prefix ?: "${id}_indexed"
    def fasta_file = fasta ? "-fasta ${fasta}" : ""


    """
    PeptideIndexer \\
        -in ${idxml} \\
        ${fasta_file} \\
        -out ${prefix}.idXML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${id}_indexed"

    """
    touch ${prefix}.idXML
    """
}
