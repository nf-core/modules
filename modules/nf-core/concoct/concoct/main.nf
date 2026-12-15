// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONCOCT_CONCOCT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        coverage_file: Path,
        fasta: Path,
        concoct_concoct_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        args_txt: file("*_args.txt"),
        clustering_csv: file("*_clustering_gt1000.csv"),
        log_txt: file("*_log.txt"),
        original_data_csv: file("*_original_data_gt1000.csv"),
        pca_components_csv: file("*_PCA_components_data_gt1000.csv"),
        pca_transformed_csv: file("*_PCA_transformed_data_gt1000.csv"),
    )

    script:
    def args = concoct_concoct_args ?: ''
    def prefix = output_prefix ?: id
    """
    concoct \\
        ${args} \\
        --threads ${task.cpus} \\
        --coverage_file ${coverage_file} \\
        --composition_file ${fasta} \\
        -b ${prefix}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_args.txt
    touch ${prefix}_clustering_gt1000.csv
    touch ${prefix}_log.txt
    touch ${prefix}_original_data_gt1000.csv
    touch ${prefix}_PCA_components_data_gt1000.csv
    touch ${prefix}_PCA_transformed_data_gt1000.csv

    """
}
