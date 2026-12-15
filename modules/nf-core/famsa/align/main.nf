// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAMSA_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        tree: Path?,
        compress: Boolean,
        famsa_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("${prefix}.aln${compress ? '.gz' : ''}"),
    )

    script:
    def args = famsa_align_args ?: ''
    def compress_args = compress ? '-gz' : ''
    prefix = output_prefix ?: id
    def options_tree = tree ? "-gt import ${tree}" : ""
    """
    famsa ${options_tree} \\
        ${compress_args} \\
        ${args} \\
        -t ${task.cpus} \\
        ${fasta} \\
        ${prefix}.aln${compress ? '.gz' : ''}
    """

    stub:
    def args = famsa_align_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    ${compress ? "echo '' | gzip > ${prefix}.aln.gz" : "touch ${prefix}.aln"}
    """
}
