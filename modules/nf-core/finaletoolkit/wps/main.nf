// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_WPS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        site_bed: Path,
        chromosome_sizes: Path,
        finaletoolkit_wps_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bigwig: file("${prefix}.bw"),
    )

    script:
    def args = finaletoolkit_wps_args ?: ''
    prefix = output_prefix ?: "${id}_wps"
    """
    finaletoolkit \\
        wps \\
        -w ${task.cpus} \\
        -c ${chromosome_sizes} \\
        ${bam} \\
        ${site_bed} \\
        ${args} \\
        -o "${prefix}.bw"
    """

    stub:
    def args = finaletoolkit_wps_args ?: ''
    prefix = output_prefix ?: "${id}_wps"
    """
    echo ${args}

    touch "${prefix}.bw"
    """
}
