// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RHOCALL_ANNOTATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        roh: Path,
        bed: Path?,
        rhocall_annotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_rhocall.vcf"),
    )

    script:
    def args = rhocall_annotate_args ?: ''
    def prefix = output_prefix ?: id
    def az_bed = bed ? "-b ${bed}" : ''
    """
    export MPLCONFIGDIR=\$PWD

    rhocall \\
        annotate \\
        ${args} \\
        ${az_bed} \\
        -r ${roh} \\
        -o ${prefix}_rhocall.vcf \\
        ${vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$PWD

    touch ${prefix}_rhocall.vcf
    """
}
