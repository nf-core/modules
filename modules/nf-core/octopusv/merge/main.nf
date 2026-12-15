// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svcfs: List<Path>,
        input_list: Path?,
        specific_svcfs: List<String>,
        strategy_flag: String?,
        octopusv_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        svcf: file("*.svcf"),
        upset_plot: file("*.png", optional: true),
    )

    script:
    def args = (octopusv_merge_args ?: '').trim()
    def prefix = output_prefix ?: id
    def input_files_arg = input_list ? '' : svcfs.collect { svcf -> "--input-file ${svcf}" }.join(' ')
    def input_list_arg = input_list ? "--input-list ${input_list}" : ''
    def merge_strategy = (strategy_flag ?: '').trim() ?: 'union'
    def merge_strategy_arg = merge_strategy == 'specific'
        ? specific_svcfs.collect { svcf -> "--specific ${svcf}" }.join(' ')
        : "--${merge_strategy}"

    """
    octopusv merge ${input_files_arg} \\
        ${input_list_arg} \\
        --output-file ${prefix}.svcf \\
        ${merge_strategy_arg} \\
        ${args}
    """

    stub:
    def args = (octopusv_merge_args ?: '').trim()
    def prefix = output_prefix ?: id
    def input_files_arg = input_list ? '' : svcfs.collect { svcf -> "--input-file ${svcf}" }.join(' ')
    def input_list_arg = input_list ? "--input-list ${input_list}" : ''
    def merge_strategy = (strategy_flag ?: '').trim() ?: 'union'
    def merge_strategy_arg = merge_strategy == 'specific'
        ? specific_svcfs.collect { svcf -> "--specific ${svcf}" }.join(' ')
        : "--${merge_strategy}"
    """
    echo ${input_files_arg} ${input_list_arg} ${merge_strategy_arg} ${args}

    touch ${prefix}.svcf
    """
}
