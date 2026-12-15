// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_COMPUTEMATRIX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bigwig: Path,
        bed: Path,
        blacklist: Path?,
        deeptools_computematrix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matrix: file("*.mat.gz"),
        table: file("*.mat.tab"),
    )

    script:
    def args = deeptools_computematrix_args ?: ''
    def prefix = output_prefix ?: id
    def blacklist_cmd = blacklist ? "--blackListFileName ${blacklist}" : ""

    """
    computeMatrix \\
        ${args} \\
        --regionsFileName ${bed} \\
        --scoreFileName ${bigwig} \\
        --outFileName ${prefix}.computeMatrix.mat.gz \\
        --outFileNameMatrix ${prefix}.computeMatrix.vals.mat.tab \\
        --numberOfProcessors ${task.cpus} \\
        ${blacklist_cmd}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.computeMatrix.mat.gz
    touch ${prefix}.computeMatrix.vals.mat.tab
    """
}
