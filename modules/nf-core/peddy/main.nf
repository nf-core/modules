// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PEDDY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path,
        ped: Path,
        sites: Path?,
        peddy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vs_html: file("${prefix}.vs.html"),
        html: file("${prefix}.html"),
        ped: file("${prefix}.peddy.ped"),
        het_check_png: file("${prefix}.het_check.png", optional: true),
        ped_check_png: file("${prefix}.ped_check.png", optional: true),
        sex_check_png: file("${prefix}.sex_check.png", optional: true),
        het_check_csv: file("${prefix}.het_check.csv", optional: true),
        ped_check_csv: file("${prefix}.ped_check.csv", optional: true),
        sex_check_csv: file("${prefix}.sex_check.csv", optional: true),
        ped_check_rel_difference_csv: file("${prefix}.ped_check.rel-difference.csv", optional: true),
    )

    script:
    def args = peddy_args ?: ''
    prefix = output_prefix ?: id
    def sites_arg = sites ? "--sites ${sites}" : ''
    if (sites && args.contains('--sites')) {
        error("Double definition of --sites (in sites channel and in ext.args)")
    }
    """
    peddy \\
        ${args} \\
        --prefix ${prefix} \\
        -p ${task.cpus} \\
        ${vcf} \\
        ${sites_arg} \\
        ${ped}
    """

    stub:
    def args = peddy_args ?: ''
    prefix = output_prefix ?: id
    if (sites && args.contains('--sites')) {
        error("Double definition of --sites (in sites channel and in ext.args)")
    }
    """
    touch ${prefix}.vs.html
    touch ${prefix}.html
    touch ${prefix}.peddy.ped
    touch ${prefix}.het_check.csv
    touch ${prefix}.ped_check.csv
    touch ${prefix}.sex_check.csv
    touch ${prefix}.het_check.png
    touch ${prefix}.ped_check.png
    touch ${prefix}.sex_check.png
    touch ${prefix}.ped_check.rel-difference.csv
    """
}
