// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_SORTVCF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        fasta: Path?,
        dict: Path?,
        picard_sortvcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_sorted.vcf.gz"),
    )

    script:
    def args = picard_sortvcf_args ?: ''
    def prefix = output_prefix ?: id
    def seq_dict = dict ? "--SEQUENCE_DICTIONARY ${dict}" : ""
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard SortVcf] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        SortVcf \\
        --INPUT ${vcf} \\
        ${args} \\
        ${seq_dict} \\
        ${reference} \\
        --OUTPUT ${prefix}_sorted.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_sorted.vcf.gz
    touch ${prefix}.bam.bai
    touch ${prefix}.MarkDuplicates.metrics.txt
    """
}
