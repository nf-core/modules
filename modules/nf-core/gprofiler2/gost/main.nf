// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GPROFILER2_GOST {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        de_file: Path,
        gmt_file: Path?,
        background_file: Path?,
        gprofiler2_gost_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/gprofiler2_gost.R", checkIfExists: true), 'gprofiler2_gost.R'

    output:
    record(
        id: id,
        all_enrich: file("*.gprofiler2.all_enriched_pathways.tsv"),
        rds: file("*.gprofiler2.gost_results.rds", optional: true),
        plot_png: file("*.gprofiler2.gostplot.png", optional: true),
        plot_html: file("*.gprofiler2.gostplot.html", optional: true),
        sub_enrich: files("*.gprofiler2.*.sub_enriched_pathways.tsv", optional: true),
        sub_plot: files("*.gprofiler2.*.sub_enriched_pathways.png", optional: true),
        filtered_gmt: file("*ENSG_filtered.gmt", optional: true),
        session_info: file("*R_sessionInfo.log"),
    )

    script:
    def args = gprofiler2_gost_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./gprofiler2_gost.R '${de_file.name}' '${gmt_file?.name ?: ''}' '${background_file?.name ?: ''}' '${prefix}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gprofiler2.all_enriched_pathways.tsv
    touch ${prefix}.gprofiler2.gost_results.rds
    touch ${prefix}.gprofiler2.gostplot.png
    touch ${prefix}.gprofiler2.gostplot.html
    touch ${prefix}.gprofiler2.*.sub_enriched_pathways.tsv
    touch ${prefix}.gprofiler2.*.sub_enriched_pathways.png
    touch ${prefix}.ENSG_filtered.gmt
    touch ${prefix}.R_sessionInfo.log
    """
}
