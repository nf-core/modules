// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KALLISTO_INDEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        kallisto_index_args: String?
    )

    output:
    record(
        id: id,
        index: file("kallisto"),
    )

    script:
    def args = kallisto_index_args ?: ''
    """
    kallisto \\
        index \\
        ${args} \\
        -i kallisto \\
        ${fasta}
    """

    stub:
    """
    mkdir kallisto
    """
}
