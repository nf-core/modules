// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENESCOPEFK {
    tag id
    label 'process_low'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    container 'ghcr.io/nbisweden/fastk_genescopefk_merquryfk:1.2'

    input:
    record(
        id: String,
        fastk_histex_histogram: Path,
        genescopefk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        linear_plot: files("*_linear_plot.png"),
        log_plot: files("*_log_plot.png"),
        model: file("*_model.txt"),
        summary: file("*_summary.txt"),
        transformed_linear_plot: file("*_transformed_linear_plot.png"),
        transformed_log_plot: file("*_transformed_log_plot.png"),
        log: file("*_genescopefk.log"),
        kmer_cov: env('KMERCOV'),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("GENESCOPEFK module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    def args = genescopefk_args ?: ''
    def prefix = output_prefix ?: id
    """
    GeneScopeFK.R \\
        ${args} \\
        --input ${fastk_histex_histogram} \\
        --output . \\
        --name_prefix ${prefix} > ${prefix}_genescopefk.log

    printf -v KMERCOV "%.2f" \$( grep "^kmercov" *_model.txt | cut -d" " -f2 )
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}_linear_plot.png"
    touch "${prefix}_log_plot.png"
    touch "${prefix}_model.txt"
    touch "${prefix}_summary.txt"
    touch "${prefix}_transformed_linear_plot.png"
    touch "${prefix}_transformed_log_plot.png"
    touch "${prefix}_genescopefk.log"

    printf -v KMERCOV "%.2f" \$( grep "^kmercov" *_model.txt | cut -d" " -f2 )
    """
}
