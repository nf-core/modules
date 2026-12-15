// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_COMPUTEMATRIXOPERATIONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        matrix: Path,
        deeptools_computematrixoperations_args: String?,
        deeptools_computematrixoperations_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        matrix: file("*.mat.gz"),
    )

    script:
    def args = deeptools_computematrixoperations_args ?: '' // controls the main command - sort, relabel etc
    def args2 = deeptools_computematrixoperations_args2 ?: '' // accessory commands, needed to fine tune tool function
    def prefix = output_prefix ?: id
    """
    computeMatrixOperations \\
        ${args} \\
        -m ${matrix} \\
        -o ${prefix}.mat.gz \\
        ${args2}
    """

    stub:
    def args = deeptools_computematrixoperations_args ?: ''
    def args2 = deeptools_computematrixoperations_args2 ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    echo ${args2}
    echo "" | gzip > ${prefix}.mat.gz
    """
}
