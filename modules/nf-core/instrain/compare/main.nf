// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INSTRAIN_COMPARE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        profiles: List<Path>,
        stb_file: Path?,
        instrain_compare_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        compare: file("*.IS_compare", type: 'dir'),
        comparisons_table: file("*.IS_compare/output/*.IS_compare_comparisonsTable.tsv", optional: true),
        pooled_snv: file("*.IS_compare/output/*.IS_compare_pooled_SNV_data.tsv"),
        snv_keys: file("*.IS_compare/output/*.IS_compare_pooled_SNV_data_keys.tsv"),
        snv_info: file("*.IS_compare/output/*.IS_compare_pooled_SNV_info.tsv"),
    )

    script:
    def args = instrain_compare_args ?: ''
    def prefix = output_prefix ?: id
    def stb_args = stb_file ? "-s ${stb_file}" : ''
    """
    inStrain \\
        compare \\
        -i ${profiles.join(' ')} \\
        -o ${prefix}.IS_compare \\
        --processes ${task.cpus} \\
        --bams ${bams.join(' ')} \\
        ${stb_args} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}.IS_compare/output
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_pooled_SNV_info.tsv
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_comparisonsTable.tsv
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_pooled_SNV_data.tsv
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_pooled_SNV_data_keys.tsv
    """
}
