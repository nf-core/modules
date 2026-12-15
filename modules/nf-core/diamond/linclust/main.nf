// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIAMOND_LINCLUST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        diamond_linclust_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clusters: file("${prefix}.tsv"),
    )

    script:
    def args = diamond_linclust_args ?: ''
    prefix = output_prefix ?: id
    def mem = "${task.memory.toKilo()}K"
    """
    diamond \\
        linclust \\
        ${args} \\
        -M ${mem} \\
        -p ${task.cpus} \\
        --db ${fasta} \\
        --out ${prefix}.tsv
    """

    stub:
    def args = diamond_linclust_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"
    touch ${prefix}.tsv
    """
}
