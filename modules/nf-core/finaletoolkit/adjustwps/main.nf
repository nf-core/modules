// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_ADJUSTWPS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        wps_bigwig: Path,
        site_bed: Path,
        chromosome_sizes: Path,
        finaletoolkit_adjustwps_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bigwig: file("${prefix}.bw"),
    )

    script:
    def args = finaletoolkit_adjustwps_args ?: ''
    prefix = output_prefix ?: "${id}_wps_adjusted"
    """
    finaletoolkit \\
        adjust-wps \\
        -w ${task.cpus} \\
        ${wps_bigwig} \\
        ${site_bed} \\
        ${chromosome_sizes} \\
        ${args} \\
        -o "${prefix}.bw"
    """

    stub:
    def args = finaletoolkit_adjustwps_args ?: ''
    prefix = output_prefix ?: "${id}_wps_adjusted"
    """
    echo ${args}

    touch "${prefix}.bw"
    """
}
