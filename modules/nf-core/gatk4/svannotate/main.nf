// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_SVANNOTATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        bed: Path?,
        non_coding_bed: Path?,
        fasta: Path?,
        fasta_fai: Path?,
        dict: Path?,
        gtf: Path?,
        gatk4_svannotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi")
    )

    script:
    def args = gatk4_svannotate_args ?: ''
    def prefix = output_prefix ?: id

    def intervals = bed ? "--intervals ${bed}" : ""
    def reference = fasta ? "--reference ${fasta}" : ""
    def transcripts = gtf ? "--protein-coding-gtf ${gtf}" : ""
    def non_coding = non_coding_bed ? "--non-coding-bed ${non_coding_bed}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK SVAnnotate] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        SVAnnotate \\
        --variant ${vcf} \\
        --output ${prefix}.vcf.gz \\
        ${intervals} \\
        ${reference} \\
        ${transcripts} \\
        ${non_coding} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
