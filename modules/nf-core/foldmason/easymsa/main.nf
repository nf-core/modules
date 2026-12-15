// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDMASON_EASYMSA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdbs: List<Path>,
        tree: Path?,
        compress: Boolean,
        foldmason_easymsa_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        msa_3di: file("${prefix}_3di.fa${compress ? '.gz' : ''}"),
        msa_aa: file("${prefix}_aa.fa${compress ? '.gz' : ''}"),
    )

    script:
    def args = foldmason_easymsa_args ?: ''
    prefix = output_prefix ?: id
    def options_tree = tree ? "--guide-tree ${tree}" : ""
    """
    foldmason easy-msa \\
        ${pdbs.join(' ')} \\
        ${prefix} \\
        tmp \\
        ${options_tree} \\
        ${args} \\
        --threads ${task.cpus}

    if ${compress}; then
        pigz -p ${task.cpus} ${prefix}_3di.fa
        pigz -p ${task.cpus} ${prefix}_aa.fa
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo ""  ${compress ? '| gzip' : ''} > ${prefix}_3di.fa${compress ? '.gz' : ''}
    echo ""  ${compress ? '| gzip' : ''} > ${prefix}_aa.fa${compress ? '.gz' : ''}
    """
}
