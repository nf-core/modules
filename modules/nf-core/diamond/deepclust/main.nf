// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIAMOND_DEEPCLUST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        save_aln: Boolean,
        diamond_deepclust_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clusters: file("${prefix}.tsv"),
        alignment: file("${prefix}.aln", optional: true),
    )

    script:
    def args = diamond_deepclust_args ?: ''
    prefix = output_prefix ?: id
    def aln_out = save_aln ? "--aln-out ${prefix}.aln" : ''
    """
    diamond \\
        deepclust \\
        ${args} \\
        --memory-limit  "${task.memory.toGiga()}G" \\
        -p ${task.cpus} \\
        --db ${fasta} \\
        --out ${prefix}.tsv \\
        ${aln_out}
    """

    stub:
    def args = diamond_deepclust_args ?: ''
    prefix = output_prefix ?: id
    def aln_out = save_aln ? "touch ${prefix}.aln" : ''
    """
    echo "${args}"
    touch ${prefix}.tsv
    ${aln_out}
    """
}
