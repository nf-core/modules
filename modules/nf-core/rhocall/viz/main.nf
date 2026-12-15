// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RHOCALL_VIZ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        roh: Path,
        rhocall_viz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("${prefix}/${prefix}.bed"),
        wig: file("${prefix}/${prefix}.wig"),
    )

    script:
    def args = rhocall_viz_args ?: ''
    prefix = output_prefix ?: id
    """
    rhocall \\
        viz \\
        ${args} \\
        -r ${roh} \\
        --out_dir ${prefix} \\
        ${vcf}

    mv ${prefix}/output.bed ${prefix}/${prefix}.bed
    mv ${prefix}/output.wig ${prefix}/${prefix}.wig
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/${prefix}.bed
    touch ${prefix}/${prefix}.wig
    """
}
