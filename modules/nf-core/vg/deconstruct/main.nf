// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VG_DECONSTRUCT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        pb: Path?,
        gbwt: Path?,
        vg_deconstruct_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = vg_deconstruct_args ?: ''
    def prefix = output_prefix ?: id
    def snarls = pb ? "--snarls ${pb}" : ""
    def gbwt_arg = gbwt ? "--gbwt ${gbwt}" : ""
    """
    vg deconstruct \\
        --threads ${task.cpus} \\
        ${args} \\
        ${snarls} \\
        ${gbwt_arg} \\
        ${gfa} > ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf
    """
}
