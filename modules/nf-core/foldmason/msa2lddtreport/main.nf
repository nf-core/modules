// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDMASON_MSA2LDDTREPORT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        msa: Path,
        db: Set<Path>,
        pdbs: Set<Path>,
        tree: Path?,
        foldmason_msa2lddtreport_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("${prefix}.html"),
    )

    script:
    def args = foldmason_msa2lddtreport_args ?: ''
    prefix = output_prefix ?: id
    def options_tree = tree ? "--guide-tree ${tree}" : ""
    """
    foldmason msa2lddtreport \\
        ${id} \\
        ${msa} \\
        ${prefix}.html \\
        ${args} \\
        ${options_tree} \\
        --threads ${task.cpus}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    """
}
