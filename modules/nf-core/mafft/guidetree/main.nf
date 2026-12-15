// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAFFT_GUIDETREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mafft_guidetree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tree: file("*.dnd"),
    )

    script:
    def args = mafft_guidetree_args ?: ''
    def prefix = output_prefix ?: id
    """
    mafft \\
        --thread ${task.cpus} \\
        --retree 0 \\
        ${args} \\
        --treeout ${fasta} > log.txt

    mv *.tree ${prefix}.dnd.tmp

    # remove all prefixes added by mafft which make the output incompatible with other tools
    awk '{gsub(/^[0-9]+_/, ""); print}' ${prefix}.dnd.tmp > ${prefix}.dnd
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dnd
    """
}
