// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWA_SAMPE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        read_group: String?,
        reads: List<Path>,
        sai: List<Path>,
        index: Path,
        bwa_sampe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = bwa_sampe_args ?: ''
    def prefix = output_prefix ?: id
    def read_group_flag = read_group ? "-r ${read_group}" : ""

    """
    INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`

    bwa sampe \\
        ${args} \\
        ${read_group_flag} \\
        \$INDEX \\
        ${sai.join(' ')} \\
        ${reads.join(' ')} | samtools sort -@ ${task.cpus} -O bam - > ${prefix}.bam

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
