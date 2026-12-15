// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BUSCO_PHYLOGENOMICS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        busco: Path,
        busco_phylogenomics_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gene_trees: file("${prefix}/gene_trees_single_copy/", type: 'dir'),
        supermatrix: file("${prefix}/supermatrix/", type: 'dir'),
    )

    script:
    def args = busco_phylogenomics_args ?: ''
    prefix = output_prefix ?: id
    """
    BUSCO_phylogenomics.py \\
        -i ${busco} \\
        -o ${prefix} \\
        -t ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    mkdir ${prefix}/gene_trees_single_copy
    mkdir ${prefix}/supermatrix

    touch ${prefix}/gene_trees_single_copy/ALL.tree
    touch ${prefix}/supermatrix/SUPERMATRIX.fasta
    touch ${prefix}/supermatrix/SUPERMATRIX.partitions.nex
    touch ${prefix}/supermatrix/SUPERMATRIX.phylip
    """
}
