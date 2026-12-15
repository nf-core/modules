// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REGENIE_STEP2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plink_genotype_file: Path,
        plink_variant_file: Path,
        plink_sample_file: Path,
        predictions: Path,
        loco_files: List<Path>,
        pheno: Path,
        covar: Path?,
        bsize: Integer,
        regenie_step2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("*.regenie.gz"),
        log: file("*.log"),
    )

    script:
    def args = regenie_step2_args ?: ''
    def covar_arg = covar ? "--covarFile ${covar}" : ''
    def genotype_flag = plink_genotype_file.name.endsWith('.pgen') ? '--pgen' : '--bed'
    def input_prefix = plink_genotype_file.baseName
    def prefix = output_prefix ?: id

    """
    regenie \\
        --step 2 \\
        ${genotype_flag} ${input_prefix} \\
        --phenoFile ${pheno} \\
        --pred ${predictions} \\
        ${covar_arg} \\
        --bsize ${bsize} \\
        --gz \\
        --threads ${task.cpus} \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def args = regenie_step2_args ?: ''
    def prefix = output_prefix ?: id
    def pheno_match = args =~ /--phenoColList\s+(\S+)/
    def pheno_suffix = pheno_match.find() ? "_${pheno_match.group(1)}" : ''
    """
    echo "" | gzip > ${prefix}${pheno_suffix}.regenie.gz
    touch ${prefix}.log
    """
}
