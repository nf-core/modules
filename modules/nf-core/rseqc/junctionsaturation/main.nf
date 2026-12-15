// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_JUNCTIONSATURATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path,
        rseqc_junctionsaturation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
        rscript: file("*.r"),
    )

    script:
    def args = rseqc_junctionsaturation_args ?: ''
    def prefix = output_prefix ?: id
    """
    junction_saturation.py \\
        -i ${bam} \\
        -r ${bed} \\
        -o ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.junctionSaturation_plot.pdf
    touch ${prefix}.junctionSaturation_plot.r
    """
}
