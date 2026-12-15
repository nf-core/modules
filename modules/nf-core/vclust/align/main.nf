// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCLUST_ALIGN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        filter: Path?,
        save_alignment: Boolean,
        vclust_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
        ids: file("*.ids.tsv"),
        aln: file("*.aln.tsv", optional: true),
    )

    script:
    def args = vclust_align_args ?: ''
    prefix = output_prefix ?: id
    def filter_argument = filter ? "--filter ${filter}" : ''
    def save_alignment_option = save_alignment ? "--out-aln ${prefix}.aln.tsv" : ''
    """
    vclust \\
        align \\
        ${args} \\
        ${filter_argument} \\
        ${save_alignment_option} \\
        -t ${task.cpus} \\
        -i ${fasta} \\
        -o ${prefix}.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}.ids.tsv
    touch ${prefix}.aln.tsv
    """
}
