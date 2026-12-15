// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_ASEREADCOUNTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        vcf: Path,
        tbi: Path,
        fasta: Path?,
        fai: Path,
        dict: Path,
        intervals: Path?,
        gatk4_asereadcounter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("*_ase.csv")
    )

    script:
    def args = gatk4_asereadcounter_args ?: ''
    def prefix = output_prefix ?: id
    def reference_command = fasta ? "--reference ${fasta}" : ""
    def dictionary_command = fasta ? "--sequence-dictionary ${dict}" : ""
    def intervals_command = intervals ? "--intervals ${intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK ASEReadCounter] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ASEReadCounter \\
        --output ${prefix}_ase.csv \\
        --input ${bam} \\
        --variant ${vcf} \\
        ${reference_command} \\
        ${intervals_command} \\
        ${dictionary_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_ase.csv
    """
}
