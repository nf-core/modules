// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TMB_PYTMB {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        bed: Path?,
        eff_genome_size: String?,
        var_config: Path,
        db_config: Path,
        tmb_pytmb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tmb_log: file("*.log"),
        export_vcf: file("*_export.vcf.gz"),
        debug_vcf: file("*_debug.vcf.gz", optional: true),
    )

    script:
    def args = tmb_pytmb_args ?: ''
    def prefix = output_prefix ?: id

    if (eff_genome_size && bed) {
        log.warn("Both 'eff_genome_size' and 'bed' were provided. 'eff_genome_size' will be used.")
    }
    else if (!eff_genome_size && !bed) {
        log.error("One of 'eff_genome_size' or 'bed' must be provided.")
    }

    def genome_size = eff_genome_size ? "--effGenomeSize ${eff_genome_size}" : "--bed ${bed}"

    """
    pyTMB \\
        ${args} \\
        -i ${vcf} \\
        --export ${prefix}_export.vcf.gz \\
        ${genome_size} \\
        --dbConfig ${db_config} \\
        --varConfig ${var_config} > ${prefix}.log
    """

    stub:
    def args = tmb_pytmb_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.log
    echo "" | gzip > ${prefix}_export.vcf.gz
    echo "" | gzip > ${prefix}_debug.vcf.gz
    """
}
