// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTME {
    tag "${infile}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        infile: Path,
        initial_tree: Path?,
        fastme_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        nwk: file("*.nwk"),
        stats: file("*_stat.txt"),
        matrix: file("*.matrix.phy", optional: true),
        bootstrap: file("*.bootstrap", optional: true)
    )

    script:
    def args    = fastme_args ?: ''
    def prefix  = output_prefix ?: "${infile}"
    def initarg = initial_tree ? "-u ${initial_tree}" : ''
    def matarg  = args.contains("-O") ? "-O ${prefix}.matrix.phy" : ''
    def bootarg = args.contains("-B") ? "-B ${prefix}.bootstrap" : ''
    """
    fastme \\
        ${args} \\
        -i ${infile} \\
        ${initarg} \\
        -o ${prefix}.nwk \\
        ${matarg} \\
        ${bootarg} \\
        -T ${task.cpus}
    """

    stub:
    def args   = fastme_args ?: ''
    def prefix = output_prefix ?: "${infile}"
    def mat    = args.contains("-O") ? "touch ${prefix}.matrix.phy" : ''
    def boot   = args.contains("-B") ? "touch ${prefix}.bootstrap" : ''
    """
    touch ${prefix}.nwk
    touch ${prefix}_stat.txt
    ${mat}
    ${boot}
    """
}
