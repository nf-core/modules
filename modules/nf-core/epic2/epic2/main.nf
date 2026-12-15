// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EPIC2_EPIC2 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ipbam: Path,
        controlbam: Path?,
        epic2_epic2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = epic2_epic2_args ?: ''
    def prefix = output_prefix ?: id
    def control = controlbam ? "--control ${controlbam}" : ''
    """
    epic2 \\
        ${args} \\
        ${control} \\
        --treatment ${ipbam} \\
        -o ${prefix}.bed \\
    """

    stub:
    def args = epic2_epic2_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.bed
    """
}
