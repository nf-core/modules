// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process YARA_MAPPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: List<Path>,
        yara_mapper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("*.mapped.bam"),
        bai: files("*.mapped.bam.bai"),
    )

    script:
    def args = yara_mapper_args ?: ''
    def prefix = output_prefix ?: id
    def index_prefix = index[0].baseName.substring(0, index[0].baseName.lastIndexOf('.'))
    if (single_end) {
        """
        yara_mapper \\
            ${args} \\
            -t ${task.cpus} \\
            -f bam \\
            ${index_prefix} \\
            ${reads.join(' ')} | samtools view -@ ${task.cpus} -hb -F4 | samtools sort -@ ${task.cpus} > ${prefix}.mapped.bam

        samtools index -@ ${task.cpus} ${prefix}.mapped.bam
        """
    }
    else {
        """
        yara_mapper \\
            ${args} \\
            -t ${task.cpus} \\
            -f bam \\
            ${index_prefix} \\
            ${reads[0]} \\
            ${reads[1]} > output.bam

        samtools view -@ ${task.cpus} -hF 4 -f 0x40 -b output.bam | samtools sort -@ ${task.cpus} > ${prefix}_1.mapped.bam
        samtools view -@ ${task.cpus} -hF 4 -f 0x80 -b output.bam | samtools sort -@ ${task.cpus} > ${prefix}_2.mapped.bam

        samtools index -@ ${task.cpus} ${prefix}_1.mapped.bam
        samtools index -@ ${task.cpus} ${prefix}_2.mapped.bam
        """
    }

    stub:
    def prefix = output_prefix ?: id
    if (single_end) {
        """
        touch ${prefix}.mapped.bam
        touch ${prefix}.mapped.bam.bai
        """
    }
    else {
        """
        touch ${prefix}_1.mapped.bam
        touch ${prefix}_2.mapped.bam.bai
        """
    }
}
