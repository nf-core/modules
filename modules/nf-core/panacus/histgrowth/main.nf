// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PANACUS_HISTGROWTH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        bed_subset: Path?,
        bed_exclude: Path?,
        tsv_groupby: Path?,
        panacus_histgrowth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.{tsv,html}"),
    )

    script:
    def args = panacus_histgrowth_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--output-format table") || args.contains("-o table")
        ? "tsv"
        : args.contains("--output-format html") || args.contains("-o html")
            ? "html"
            : "tsv"
    def subset_query = bed_subset ? "--subset ${bed_subset}" : ""
    def exclude_query = bed_exclude ? "--exclude ${bed_exclude}" : ""
    def groupby_query = tsv_groupby ? "--groupby ${tsv_groupby}" : ""
    """
    panacus \\
        histgrowth \\
        ${args} \\
        ${subset_query} \\
        ${exclude_query} \\
        ${groupby_query} \\
        --threads ${task.cpus} \\
        ${gfa} > ${prefix}.${extension}
    """

    stub:
    def args = panacus_histgrowth_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--output-format table") || args.contains("-o table")
        ? "tsv"
        : args.contains("--output-format html") || args.contains("-o html")
            ? "html"
            : "tsv"
    """
    touch ${prefix}.${extension}
    """
}
