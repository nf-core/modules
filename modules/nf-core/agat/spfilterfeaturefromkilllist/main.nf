// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPFILTERFEATUREFROMKILLLIST {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: Path,
        kill_list: Path,
        config: Path?,
        agat_spfilterfeaturefromkilllist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
    )

    script:
    def args = agat_spfilterfeaturefromkilllist_args ?: ''
    def prefix = output_prefix ?: id
    def config_param = config ? "--config ${config}" : ''
    if ("${gff}" == "${prefix}.gff") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    agat_sp_filter_feature_from_kill_list.pl \\
        --gff ${gff} \\
        --kill_list ${kill_list} \\
        ${config_param} \\
        ${args} \\
        --output "${prefix}.gff"
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${gff}" == "${prefix}.gff") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch "${prefix}.gff"
    """
}
