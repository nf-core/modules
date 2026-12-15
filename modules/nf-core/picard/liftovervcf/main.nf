// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_LIFTOVERVCF {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_vcf: Path,
        dict: Path,
        fasta: Path,
        chain: Path,
        picard_liftovervcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf_lifted: file("*.lifted.vcf.gz"),
        vcf_unlifted: file("*.unlifted.vcf.gz"),
    )

    script:
    def args = picard_liftovervcf_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard LiftoverVcf] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        LiftoverVcf \\
        ${args} \\
        --INPUT ${input_vcf} \\
        --OUTPUT ${prefix}.lifted.vcf.gz \\
        --CHAIN ${chain} \\
        --REJECT ${prefix}.unlifted.vcf.gz \\
        --REFERENCE_SEQUENCE ${fasta}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.lifted.vcf.gz
    echo "" | gzip > ${prefix}.unlifted.vcf.gz
    """
}
