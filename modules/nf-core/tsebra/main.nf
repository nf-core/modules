// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TSEBRA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtfs: List<Path>,
        hints_files: List<Path>,
        keep_gtfs: List<Path>?,
        config: Path?,
        tsebra_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsebra_gtf: file("*.gtf"),
        tsebra_scores: file("*.tsv"),
    )

    script:
    def args = tsebra_args ?: ''
    def prefix = output_prefix ?: id
    def gtf_arg = '-g ' + gtfs.collect { gtf -> "${gtf}" }.join(',')
    def hints_arg = '-e ' + hints_files.collect { hint -> "${hint}" }.join(',')
    def keep_arg = keep_gtfs ? ('-k ' + keep_gtfs.collect { gtf -> "${gtf}" }.join(',')) : ''
    def config_arg = config ? "-c ${config}" : ''
    """
    tsebra.py \\
        ${gtf_arg} \\
        ${hints_arg} \\
        ${keep_arg} \\
        ${config_arg} \\
        ${args} \\
        -o ${prefix}.gtf \\
        -s ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gtf
    touch ${prefix}.tsv
    """
}
