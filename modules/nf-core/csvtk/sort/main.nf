// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CSVTK_SORT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        csv: Path,
        in_format: String,
        out_format: String,
        csvtk_sort_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs csv, 'input/*'

    output:
    record(
        id: id,
        sorted: file("${prefix}.${out_extension}"),
    )

    script:
    def args = csvtk_sort_args ?: ''
    prefix = output_prefix ?: id
    def delimiter = in_format == "tsv" ? "\t" : (in_format == "csv" ? "," : in_format)
    def out_delimiter = out_format == "tsv" ? "\t" : (out_format == "csv" ? "," : out_format)
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    csvtk \\
        sort \\
        ${args} \\
        --num-cpus ${task.cpus} \\
        --delimiter "${delimiter}" \\
        --out-delimiter "${out_delimiter}" \\
        --out-file ${prefix}.${out_extension} \\
        ${csv}
    """

    stub:
    prefix = output_prefix ?: id
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    touch ${prefix}.${out_extension}
    """
}
