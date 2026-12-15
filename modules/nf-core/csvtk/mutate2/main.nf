// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CSVTK_MUTATE2 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        in_format: String,
        out_format: String,
        csvtk_mutate2_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs input, 'inputs/csv*/*'

    output:
    record(
        id: id,
        output: file("${prefix}.${out_extension}"),
    )

    script:
    def args = csvtk_mutate2_args ?: ''
    prefix = output_prefix ?: id
    def delimiter = in_format == "tsv" ? '\'\t\'' : (in_format == "csv" ? "," : in_format)
    def out_delimiter = out_format == "tsv" ? '\'\t\'' : (out_format == "csv" ? "," : out_format)
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    csvtk \\
        mutate2 \\
        ${args} \\
        --num-cpus ${task.cpus} \\
        --delimiter ${delimiter} \\
        --out-delimiter ${out_delimiter} \\
        --out-file ${prefix}.${out_extension} \\
        ${input.join(' ')}
    """

    stub:
    def args = csvtk_mutate2_args ?: ''
    prefix = output_prefix ?: id
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    echo ${args}

    touch ${prefix}.${out_extension}
    """
}
