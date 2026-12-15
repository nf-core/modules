// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_REMLLDMS {
    tag "${id}_${phenotypes_id}"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mgrm_file: Path,
        grm_files: Set<Path>,
        phenotypes_file: Path,
        quant_covariates_file: Path?,
        cat_covariates_file: Path?,
        phenotypes_id: String,
        gcta_remlldms_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reml_results: file("*.hsq"),
    )

    script:
    def args = gcta_remlldms_args ?: ''
    def prefix = output_prefix ?: id
    def qcovar_param = quant_covariates_file ? "--qcovar ${quant_covariates_file}" : ''
    def covar_param = cat_covariates_file ? "--covar ${cat_covariates_file}" : ''
    """
    gcta \\
        --reml \\
        --mgrm ${mgrm_file} \\
        --pheno ${phenotypes_file} \\
        ${qcovar_param} \\
        ${covar_param} \\
        --out "${prefix}" \\
        --thread-num ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.hsq"
    """
}
