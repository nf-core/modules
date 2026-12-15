// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHINYNGS_APP {
    tag id
    label 'process_single'

    // To be able to pass the necessary secrets for shinyapps.io deployment,
    // this process must be configured by placing a statement like the
    // following in the nextflow.config:
    //
    // withName: SHINYNGS_APP {
    //     secret = [ 'SHINYAPPS_TOKEN', 'SHINYAPPS_SECRET' ]
    // }
    //
    // Those values must then be set in your Nextflow secrets.

    conda "${moduleDir}/environment.yml"

    input:
    // Experiment-level info
    // Differential info: contrasts and differential stats
    // Optional: GMT gene set files for enrichment (referenced via --enrichment_gene_sets)
    // Optional: per-contrast enrichment result tables (matched via --enrichment_filename_template)
    record(
        id: String,
        sample: Path,
        feature_meta: Path,
        assay_files: List<Path>,
        contrasts: Path,
        differential_results: List<Path>,
        gene_sets: List<Path>?,
        enrichment_results: List<Path>?,
        contrast_stats_assay: String,
        shinyngs_app_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        app: tuple(file("*/data.rds"), file("*/app.R")),
    )

    script:
    // For full list of available args see
    // https://github.com/pinin4fjords/shinyngs/blob/develop/exec/make_app_from_files.R
    def args = shinyngs_app_args ?: ''
    def prefix = output_prefix ?: id

    """
    make_app_from_files.R \\
        --sample_metadata "${sample}" \\
        --feature_metadata "${feature_meta}" \\
        --assay_files "${assay_files.join(',')}" \\
        --contrast_file "${contrasts}" \\
        --contrast_stats_assay "${contrast_stats_assay}" \\
        --differential_results "${differential_results.join(',')}" \\
        --output_dir "${prefix}" \\
        ${args} \\
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir -p "${prefix}"
    touch "${prefix}/data.rds"
    touch "${prefix}/app.R"
    """
}
