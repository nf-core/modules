// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VSEARCH_SORT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        sort_arg: String,
        vsearch_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
    )

    script:
    def args = vsearch_sort_args ?: ''
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    vsearch \\
        ${sort_arg} ${fasta} \\
        --threads ${task.cpus} \\
        --output ${prefix}.fasta \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fasta
    """
}
