// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPFILTERBYORFSIZE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gxf: Path,
        config: Path?,
        agat_spfilterbyorfsize_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        passed_gff: file("*.passed.gff"),
        failed_gff: file("*.failed.gff"),
    )

    script:
    def args = agat_spfilterbyorfsize_args ?: ''
    prefix = output_prefix ?: id
    def config_arg = config ? "-c ${config}" : ''
    if ("${gxf}" in ["${prefix}.passed.gff", "${prefix}.failed.gff"]) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    agat_sp_filter_by_ORF_size.pl \\
        -g ${gxf} \\
        ${args} \\
        ${config_arg} \\
        -o ${prefix}

    mv \\
        ${prefix}_NOT* \\
        "${prefix}.failed.gff"

    mv \\
        ${prefix}_* \\
        "${prefix}.passed.gff"
    """

    stub:
    prefix = output_prefix ?: id
    if ("${gxf}" in ["${prefix}.passed.gff", "${prefix}.failed.gff"]) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.passed.gff
    touch ${prefix}.failed.gff
    """
}
