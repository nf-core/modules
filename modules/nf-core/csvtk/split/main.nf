// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CSVTK_SPLIT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        csv: Path,
        in_format: String,
        out_format: String,
        csvtk_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        split_csv: files("*.${out_extension}"),
    )

    script:
    def args = csvtk_split_args ?: ''
    def prefix = output_prefix ?: id
    def delimiter = in_format == "tsv" ? "--tabs" : (in_format == "csv" ? "--delimiter ',' " : in_format)
    def out_delimiter = out_format == "tsv" ? "--out-tabs" : (out_format == "csv" ? "--out-delimiter ',' " : out_format)
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    sed -i.bak '/^##/d' ${csv}
    csvtk \\
        split \\
        ${args} \\
        --num-cpus ${task.cpus} \\
        --out-prefix ${prefix} \\
        ${delimiter} \\
        ${out_delimiter} \\
        ${csv}
    """

    stub:
    def args = csvtk_split_args ?: ''
    def prefix = output_prefix ?: id
    out_extension = args.contains('--out-delimiter "\t"') || args.contains('-D "\t"') || args.contains("-D \$'\t'") ? "tsv" : "csv"
    """
    touch ${prefix}.${out_extension}
    """
}
