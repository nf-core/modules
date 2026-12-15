// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_FASTGWA {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed_pgen: Path,
        bim_pvar: Path,
        fam_psam: Path,
        phenotype_file: Path,
        quant_covariates_file: Path?,
        cat_covariates_file: Path?,
        sparse_grm_files: Set<Path>,
        sparse_grm_id: String,
        gcta_fastgwa_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file("*.fastGWA"),
        log: file("*.log"),
    )

    script:
    def args = gcta_fastgwa_args ?: ''
    def prefix = output_prefix ?: id
    def out = prefix
    def genotype_suffix = bed_pgen.name.tokenize('.').last()
    def genotype_flag = genotype_suffix == 'pgen' ? '--pfile' : '--bfile'
    def genotype_prefix = bed_pgen.baseName
    def qcovar_arg = quant_covariates_file ? "--qcovar ${quant_covariates_file}" : ''
    def covar_arg = cat_covariates_file ? "--covar ${cat_covariates_file}" : ''
    """
    gcta \\
        ${genotype_flag} ${genotype_prefix} \\
        --grm-sparse ${sparse_grm_id} \\
        --fastGWA-mlm \\
        --pheno ${phenotype_file} \\
        ${qcovar_arg} \\
        ${covar_arg} \\
        --thread-num ${task.cpus} \\
        --out ${out} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def out = prefix
    """
    touch ${out}.fastGWA
    touch ${out}.log
    """
}
