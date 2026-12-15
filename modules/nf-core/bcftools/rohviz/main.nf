// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_ROHVIZ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        roh: Path,
        vcf: Path,
        regions_list: Path?,
        samples_file: Path?,
        bcftools_rohviz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.html"),
    )

    script:
    def args = bcftools_rohviz_args ?: ''
    def prefix = output_prefix ?: id
    def regions = regions_list ? "--regions ${regions_list}" : ''
    def samp_file = samples_file ? "--samples-file ${samples_file}" : ''

    // Set TERM=dumb to prevent zless/less from failing in non-interactive container environments

    """
    env TERM=dumb roh-viz \\
        ${args} \\
        -i ${roh} \\
        -v ${vcf}\\
        ${regions} \\
        ${samp_file} \\
        -o ${prefix}.roh-viz.html
    """

    stub:
    def args = bcftools_rohviz_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo "args: ${args}"
    touch ${prefix}.roh-viz.html
    """
}
