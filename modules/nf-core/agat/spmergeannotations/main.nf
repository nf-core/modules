// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPMERGEANNOTATIONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gffs: List<Path>,
        config: Path?,
        agat_spmergeannotations_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
    )

    script:
    def args = agat_spmergeannotations_args ?: ''
    prefix = output_prefix ?: id
    def config_param = config ? "--config ${config}" : ''
    def file_names = gffs.collect { gff_file -> gff_file.name }
    def gff_param = file_names.collect { gff_file -> "--gff ${gff_file}" }.join(' ')
    if (file_names.contains("${prefix}.gff")) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    agat_sp_merge_annotations.pl \\
        ${gff_param} \\
        ${config_param} \\
        ${args} \\
        --output ${prefix}.gff
    """

    stub:
    prefix = output_prefix ?: id
    def file_names = gffs.collect { gff_file -> gff_file.name }
    if (file_names.contains("${prefix}.gff")) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.gff
    """
}
