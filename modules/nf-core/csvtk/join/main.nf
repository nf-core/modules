// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CSVTK_JOIN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        csv: List<Path>,
        csvtk_join_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        out_file: file("${prefix}.${out_extension}"),
    )

    script:
    def args = csvtk_join_args ?: ''
    prefix = output_prefix ?: id
    out_extension = args.contains('--out-delimiter "\t"') || args.contains('-D "\t"') || args.contains("-D \$'\t'") || args.contains("-T") || args.contains("--out-tabs") ? "tsv" : "csv"
    """
    csvtk \\
        join \\
        ${args} \\
        --num-cpus ${task.cpus} \\
        --out-file ${prefix}.${out_extension} \\
        ${csv.join(' ')}
    """

    stub:
    def args = csvtk_join_args ?: ''
    prefix = output_prefix ?: id
    out_extension = args.contains('--out-delimiter "\t"') || args.contains('-D "\t"') || args.contains("-D \$'\t'") || args.contains("-T") || args.contains("--out-tabs") ? "tsv" : "csv"
    """
    touch ${prefix}.${out_extension}
    """
}
