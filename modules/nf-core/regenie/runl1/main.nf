// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REGENIE_RUNL1 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plink_genotype_file: Path,
        plink_variant_file: Path,
        plink_sample_file: Path,
        master: Path,
        snplists: List<Path>,
        l0_predictions: List<Path>,
        pheno: Path,
        covar: Path?,
        bsize: Integer?,
        regenie_runl1_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predictions: file("*_pred.list"),
        loco: files("*.loco.gz"),
        log: file("*.log"),
    )

    script:
    def args = regenie_runl1_args ?: ''
    def input_prefix = plink_genotype_file.baseName
    def prefix = output_prefix ?: input_prefix
    def genotype_flag = plink_genotype_file.name.endsWith('.pgen') ? '--pgen' : '--bed'
    def covar_arg = covar ? "--covarFile ${covar}" : ''
    def bsize_arg = bsize ?: 1000
    """
    regenie \\
        --step 1 \\
        ${genotype_flag} ${input_prefix} \\
        --phenoFile ${pheno} \\
        ${covar_arg} \\
        --bsize ${bsize_arg} \\
        --gz \\
        --threads ${task.cpus} \\
        ${args} \\
        --out ${prefix} \\
        --run-l1 ${master}
    """

    stub:
    def input_prefix = plink_genotype_file.baseName
    def prefix = output_prefix ?: input_prefix
    """
    echo "Y1 ${prefix}_1.loco.gz" > ${prefix}_pred.list
    echo "" | gzip > ${prefix}_1.loco.gz
    touch ${prefix}.log
    """
}
