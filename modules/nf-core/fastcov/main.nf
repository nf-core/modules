// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTCOV {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        index: Set<Path>,
        file_ext: String,
        fastcov_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coverage_plot: file("${prefix}.${plot_ext}"),
        log: file("log.txt"),
    )

    script:
    def args = fastcov_args ?: ""
    prefix = output_prefix ?: id
    plot_ext = file_ext.isEmpty() ? 'png' : file_ext
    """
    fastcov.py \\
        -o ${prefix}.${plot_ext} \\
        ${args} \\
        ${bam.join(' ')} > log.txt 2>&1
    """

    stub:
    def args = fastcov_args ?: ""
    prefix = output_prefix ?: id
    plot_ext = file_ext.isEmpty() ? 'png' : file_ext

    """
    echo ${args}

    touch ${prefix}.${plot_ext}
    touch log.txt
    """
}
