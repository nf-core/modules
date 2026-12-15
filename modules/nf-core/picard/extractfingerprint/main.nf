// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_EXTRACTFINGERPRINT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        haplotype_map: Path,
        fasta: Path?,
        fasta_fai: Path,
        sequence_dictionary: Path,
        picard_extractfingerprint_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = picard_extractfingerprint_args ?: ''
    def prefix = output_prefix ?: id

    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[PICARD ExtractFingerprint] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        ExtractFingerprint \\
        --INPUT ${bam} \\
        --HAPLOTYPE_MAP ${haplotype_map} \\
        --OUTPUT ${prefix}.vcf.gz \\
        ${reference} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo | gzip > '${prefix}.vcf.gz'
    touch ${prefix}.vcf.gz.tbi
    """
}
