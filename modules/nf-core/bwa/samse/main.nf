// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWA_SAMSE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        read_group: String?,
        reads: Path,
        sai: Path,
        index: Path,
        bwa_samse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = bwa_samse_args ?: ''
    def prefix = output_prefix ?: id
    def read_group_flag = read_group ? "-r ${read_group}" : ""

    """
    INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`

    bwa samse \\
        ${args} \\
        ${read_group_flag} \\
        \$INDEX \\
        ${sai} \\
        ${reads} | samtools sort -@ ${task.cpus - 1} -O bam - > ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
