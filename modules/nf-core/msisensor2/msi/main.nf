// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MSISENSOR2_MSI {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor_bam: Path,
        tumor_bam_index: Path,
        models: Path,
        msisensor2_msi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        msi: file(prefix),
        distribution: file("${prefix}_dis"),
        somatic: file("${prefix}_somatic"),
    )

    script:
    def args = msisensor2_msi_args ?: ''
    prefix = output_prefix ?: id
    """
    msisensor2 msi \\
        -b ${task.cpus} \\
        ${args} \\
        -M ${models} \\
        -t ${tumor_bam} \\
        -o ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}
    touch ${prefix}_dis
    touch ${prefix}_somatic
    """
}
