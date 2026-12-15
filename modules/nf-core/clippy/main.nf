// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLIPPY {
    tag id
    label "process_high"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        gtf: Path,
        fai: Path,
        clippy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        peaks: file("*_Peaks.bed"),
        summits: file("*_Summits.bed"),
        intergenic_gtf: file("*_intergenic_regions.gtf", optional: true),
    )

    script:
    def args = clippy_args ?: ''
    def prefix = output_prefix ?: id
    """
    clippy -i ${bed} \
        -o ${prefix} \
        -a ${gtf} \
        -g ${fai} \
        -t ${task.cpus} \
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_Peaks.bed
    touch ${prefix}_Summits.bed
    touch ${prefix}_intergenic_regions.gtf
    """
}
