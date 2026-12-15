// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_BIVARIATEREMLLDMS {
    tag "${id}_${phenotype_id}"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        phenotype_id: String,
        mgrm_file: Path,
        grm_files: Set<Path>,
        phenotype_file: Path,
        quant_covariates_file: Path?,
        cat_covariates_file: Path?,
        phenotype_col1: String?,
        phenotype_col2: String?,
        gcta_bivariateremlldms_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bivariate_results: file("*.hsq"),
        log_file: file("*.log"),
    )

    script:
    def args = gcta_bivariateremlldms_args ?: ''
    def prefix = output_prefix ?: id
    def reml_bivar_param = phenotype_col1 && phenotype_col2 ? "--reml-bivar ${phenotype_col1} ${phenotype_col2}" : "--reml-bivar"
    def qcovar_param = quant_covariates_file ? "--qcovar ${quant_covariates_file}" : ''
    def covar_param = cat_covariates_file ? "--covar ${cat_covariates_file}" : ''
    """
    gcta \\
        ${reml_bivar_param} \\
        --mgrm ${mgrm_file} \\
        --pheno "${phenotype_file}" \\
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
    touch "${prefix}.log"
    """
}
