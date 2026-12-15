// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PORECHOP_PORECHOP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        porechop_porechop_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.fastq.gz"),
        log: file("*.log"),
    )

    script:
    def args = porechop_porechop_args ?: ''
    def prefix = output_prefix ?: id
    """
    porechop \\
        -i ${reads} \\
        -t ${task.cpus} \\
        ${args} \\
        -o ${prefix}.fastq.gz \\
        > ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fastq
    gzip ${prefix}.fastq
    touch ${prefix}.log
    """
}
