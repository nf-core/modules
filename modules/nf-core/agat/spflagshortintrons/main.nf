// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPFLAGSHORTINTRONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gxf: Path,
        config: Path?,
        agat_spflagshortintrons_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
    )

    script:
    def args = agat_spflagshortintrons_args ?: ''
    def prefix = output_prefix ?: id
    def config_arg = config ? "-c ${config}" : ''
    if ("${gxf}" == "${prefix}.gff") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    agat_sp_flag_short_introns.pl \\
        ${args} \\
        --gff ${gxf} \\
        ${config_arg} \\
        -o ${prefix}.gff
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${gxf}" == "${prefix}.gff") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.gff
    """
}
