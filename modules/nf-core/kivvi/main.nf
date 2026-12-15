// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KIVVI {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        command: String,
        kivvi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.kivvi.*.json"),
        vcf: file("*.kivvi.*.vcf"),
        svg: file("*.kivvi.*.svg", optional: true),
        bam: file("*.kivvi.*.bam"),
        bai: file("*.kivvi.*.bam.bai"),
    )

    script:
    def args = kivvi_args ?: ''
    def prefix = output_prefix ?: id
    def threads = command == "d4z4" ? "--threads ${Math.min(task.cpus, 2)}" : ""
    """
    kivvi \\
        ${args} \\
        --prefix ${prefix} \\
        --out ./ \\
        --bam ${bam} \\
        ${command} \\
        ${threads}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.kivvi.${command}.json
    touch ${prefix}.kivvi.${command}.vcf
    touch ${prefix}.kivvi.${command}.svg
    touch ${prefix}.kivvi.${command}.bam
    touch ${prefix}.kivvi.${command}.bam.bai
    """
}
