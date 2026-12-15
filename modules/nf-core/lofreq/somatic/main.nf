// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LOFREQ_SOMATIC {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor: Path,
        tumor_index: Path,
        normal: Path,
        normal_index: Path,
        target_bed: Path?,
        fasta: Path,
        fai: Path,
        lofreq_somatic_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: files("*.vcf.gz"),
    )

    script:
    def args = lofreq_somatic_args ?: ""
    def prefix = output_prefix ?: id
    def options_target_bed = target_bed ? "-l ${target_bed}" : ""

    def tumor_cram = tumor.extension == "cram" ? true : false
    def normal_cram = normal.extension == "cram" ? true : false

    def tumor_out = tumor_cram ? tumor.baseName + ".bam" : "${tumor}"
    def normal_out = normal_cram ? normal.baseName + ".bam" : "${normal}"

    def samtools_cram_convert = ''
    samtools_cram_convert += normal_cram ? "    samtools view -T ${fasta} ${normal} -@ ${task.cpus} -o ${normal_out}\n" : ''
    samtools_cram_convert += normal_cram ? "    samtools index ${normal_out}\n" : ''
    samtools_cram_convert += tumor_cram ? "    samtools view -T ${fasta} ${tumor} -@ ${task.cpus} -o ${tumor_out}\n" : ''
    samtools_cram_convert += tumor_cram ? "    samtools index ${tumor_out}\n" : ''

    def samtools_cram_remove = ''
    samtools_cram_remove += tumor_cram ? "     rm ${tumor_out}\n" : ''
    samtools_cram_remove += tumor_cram ? "     rm ${tumor_out}.bai\n " : ''
    samtools_cram_remove += normal_cram ? "     rm ${normal_out}\n" : ''
    samtools_cram_remove += normal_cram ? "     rm ${normal_out}.bai\n " : ''
    """
    ${samtools_cram_convert}

    lofreq \\
        somatic \\
        --threads ${task.cpus} \\
        ${args} \\
        -f ${fasta} \\
        -t ${tumor_out} \\
        -n ${normal_out} \\
        ${options_target_bed} \\
        -o ${prefix}

    ${samtools_cram_remove}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
