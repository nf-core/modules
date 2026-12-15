// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLONALFRAMEML {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        newick: Path,
        msa: Path,
        clonalframeml_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        emsim: file("*.emsim.txt", optional: true),
        em: file("*.em.txt"),
        status: file("*.importation_status.txt"),
        newick: file("*.labelled_tree.newick"),
        fasta: file("*.ML_sequence.fasta"),
        pos_ref: file("*.position_cross_reference.txt"),
    )

    script:
    def args = clonalframeml_args ?: ''
    def prefix = output_prefix ?: id
    """
    ClonalFrameML \\
        ${newick} \\
        <(gzip -cdf ${msa}) \\
        ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.emsim.txt
    touch ${prefix}.em.txt
    touch ${prefix}.importation_status.txt
    touch ${prefix}.labelled_tree.newick
    touch ${prefix}.ML_sequence.fasta
    touch ${prefix}.position_cross_reference.txt
    """
}
