// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOLODECK_SIMULATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fai: Path,
        vcf: Path?,
        holodeck_simulate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads_1: file("*.r1.fastq.gz"),
        reads_2: file("*.r2.fastq.gz", optional: true),
        golden_bam: file("*.golden.bam", optional: true),
        golden_vcf: file("*.golden.vcf.gz", optional: true),
    )

    script:
    def args = holodeck_simulate_args ?: ''
    def prefix = output_prefix ?: id
    def vcf_arg = vcf ? "--vcf ${vcf}" : ""
    """
    holodeck \\
        simulate \\
        --reference ${fasta} \\
        ${vcf_arg} \\
        --output ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.r1.fastq.gz
    echo "" | gzip > ${prefix}.r2.fastq.gz
    """
}
