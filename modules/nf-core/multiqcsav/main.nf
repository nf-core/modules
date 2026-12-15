// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MULTIQCSAV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        xml: List<Path>,
        interop_bin: List<Path>,
        extra_multiqc_files: List<Path>?,
        multiqc_config: List<Path>?,
        multiqc_logo: Path?,
        replace_names: Path?,
        sample_names: Path?,
        multiqcsav_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs interop_bin, 'InterOp/*'
    stageAs extra_multiqc_files, '?/*'
    stageAs multiqc_config, '?/*'

    output:
    record(
        id: id,
        report: file("*.html"),
        data: file("*_data"),
        plots: file("*_plots", optional: true),
    )

    script:
    def args = multiqcsav_args ?: ''
    def prefix = output_prefix ? "--filename ${output_prefix}.html" : ''
    def config = multiqc_config ? "--config ${multiqc_config.join(' --config ')}" : ""
    def logo = multiqc_logo ? "--cl-config 'custom_logo: \"${multiqc_logo}\"'" : ''
    def replace = replace_names ? "--replace-names ${replace_names}" : ''
    def samples = sample_names ? "--sample-names ${sample_names}" : ''
    """
    multiqc \\
        --force \\
        ${args} \\
        ${config} \\
        ${prefix} \\
        ${logo} \\
        ${replace} \\
        ${samples} \\
        .
    """

    stub:
    """
    mkdir multiqc_data
    touch multiqc_data/.stub
    mkdir multiqc_plots
    touch multiqc_plots/.stub
    touch multiqc_report.html
    """
}
