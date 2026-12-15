// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMCLIPPER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bedpe: Path,
        bamclipper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.primerclipped.bam"),
        bai: file("*.primerclipped.bam.bai"),
    )

    script:
    """
    bamclipper.sh \\
        -b ${bam} \\
        -p ${bedpe} \\
        -n ${task.cpus} \\
        ${bamclipper_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.primerclipped.bam
    touch ${prefix}.primerclipped.bam.bai
    """
}
