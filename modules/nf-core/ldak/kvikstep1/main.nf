// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LDAK_KVIKSTEP1 {
    tag "${id}:${phenotype_id}"
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        phenotype_id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        phenotype_file: Path,
        quant_covariates_file: Path?,
        cat_covariates_file: Path?,
        is_binary: Boolean,
        ldak_kvikstep1_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predictions: tuple(file("${prefix}.step1.root"), file("${prefix}.step1.loco.details"), file("${prefix}.step1.loco.prs")),
        effects: file("${prefix}.step1.effects", optional: true),
        log: file("${prefix}.step1.log"),
    )

    script:
    def args = ldak_kvikstep1_args ?: ""
    def bfile_prefix = bed.baseName
    prefix = output_prefix ?: phenotype_id
    def covar_arg = quant_covariates_file ? "--covar ${quant_covariates_file}" : ""
    def factors_arg = cat_covariates_file ? "--factors ${cat_covariates_file}" : ""
    def binary_arg = is_binary ? "--binary YES" : ""
    """
    ldak6 --kvik-step1 ${prefix} \\
        --bfile ${bfile_prefix} \\
        --pheno ${phenotype_file} \\
        ${covar_arg} \\
        ${factors_arg} \\
        ${binary_arg} \\
        --max-threads ${task.cpus} \\
        ${args} \\
        2>&1 | tee ${prefix}.step1.log
    """

    stub:
    prefix = output_prefix ?: phenotype_id
    """
    touch ${prefix}.step1.root
    touch ${prefix}.step1.loco.details
    touch ${prefix}.step1.loco.prs
    touch ${prefix}.step1.effects
    touch ${prefix}.step1.log
    """
}
