// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GTFSORT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        gtfsort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gtf: file("*.sorted.${gtf.extension}"),
    )

    script:
    def args = gtfsort_args ?: ''
    def prefix = output_prefix ?: id
    """
    gtfsort \\
        -i ${gtf} \\
        -o ${prefix}.sorted.${gtf.extension} \\
        ${args} \\
        -t ${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.sorted.${gtf.extension}
    """
}
