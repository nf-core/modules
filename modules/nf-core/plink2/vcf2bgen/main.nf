// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_VCF2BGEN {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        dosage_field: String,
        bgen_reffirst: Boolean,
        sample_name_mode: String,
        plink2_vcf2bgen_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bgen_file: file("*.bgen"),
        sample_file: file("*.sample"),
        log_file: file("*.log"),
    )

    script:
    def args = plink2_vcf2bgen_args ?: ''
    def prefix = output_prefix ?: id
    def reffirst = bgen_reffirst ? "ref-first" : ""
    """
    plink2 \
        --threads ${task.cpus} \
        --memory ${task.memory.toMega()} \
        --vcf ${vcf} 'dosage=${dosage_field}' \
        --export bgen-1.2 ${reffirst}\
        --${sample_name_mode} \
        --out ${prefix} \
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bgen
    touch ${prefix}.sample
    touch ${prefix}.log
    """
}
