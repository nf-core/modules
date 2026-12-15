// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CHROMAP_INDEX {
    tag "${fasta}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        chromap_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.index"),
    )

    script:
    def args = chromap_index_args ?: ''
    def prefix = output_prefix ?: fasta.baseName
    """
    chromap \\
        -i \\
        ${args} \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        -o ${prefix}.index
    """

    stub:
    def prefix = output_prefix ?: fasta.baseName
    """
    touch ${prefix}.index
    """
}
