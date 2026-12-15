// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_PLOTCIRCOS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svcf: Path,
        fai: Path?,
        output_format: String,
        octopusv_plotcircos_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        circos: file("${prefix}.circos.${output_format}"),
        oversized_intra: file("${prefix}.circos.oversized_intra.tsv"),
    )

    script:
    def args = octopusv_plotcircos_args ?: ''
    prefix = output_prefix ?: id
    def fai_arg = fai ? "--fai ${fai}" : ""
    def supported_formats = ['pdf', 'png', 'svg']

    if (!(output_format in supported_formats)) {
        error("Unsupported Circos output format: ${output_format}. Supported formats: ${supported_formats.join(', ')}")
    }

    """
    octopusv plot-circos \\
        --input-file ${svcf} \\
        --output-file ${prefix}.circos.${output_format} \\
        --sample ${prefix} \\
        ${fai_arg} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.circos.${output_format}
    touch ${prefix}.circos.oversized_intra.tsv
    """
}
