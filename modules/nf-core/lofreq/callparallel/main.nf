// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LOFREQ_CALLPARALLEL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        lofreq_callparallel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = lofreq_callparallel_args ?: ''
    def prefix = output_prefix ?: id
    def options_intervals = intervals ? "-l ${intervals}" : ""

    def alignment_cram = bam.extension == "cram" ? true : false
    def alignment_out = alignment_cram ? bam.baseName + ".bam" : "${bam}"

    def samtools_cram_convert = ''
    samtools_cram_convert += alignment_cram ? "    samtools view -T ${fasta} ${bam} -@ ${task.cpus} -o ${alignment_out}\n" : ''
    samtools_cram_convert += alignment_cram ? "    samtools index ${alignment_out}\n" : ''

    def samtools_cram_remove = ''
    samtools_cram_remove += alignment_cram ? "    rm ${alignment_out}\n" : ''
    samtools_cram_remove += alignment_cram ? "    rm ${alignment_out}.bai\n " : ''
    """
    ${samtools_cram_convert}

    lofreq \\
        call-parallel \\
        --pp-threads ${task.cpus} \\
        ${args} \\
        ${options_intervals} \\
        -f ${fasta} \\
        -o ${prefix}.vcf.gz \\
        ${alignment_out}

    ${samtools_cram_remove}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    echo "" | gzip > ${prefix}.vcf.gz.tbi
    """
}
