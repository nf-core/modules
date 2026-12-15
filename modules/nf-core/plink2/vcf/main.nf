// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_VCF {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        plink2_vcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pgen: file("*.pgen"),
        psam: file("*.psam"),
        pvar: file("*.pvar"),
        pvar_zst: file("*.pvar.zst", optional: true),
    )

    script:
    def args = plink2_vcf_args ?: ''
    def prefix = output_prefix ?: id
    def mem_mb = task.memory.toMega()
    """
    plink2 \\
        --threads ${task.cpus} \\
        --memory ${mem_mb} \\
        ${args} \\
        --vcf ${vcf} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pgen
    touch ${prefix}.psam
    touch ${prefix}.pvar
    touch ${prefix}.pvar.zst
    """
}
