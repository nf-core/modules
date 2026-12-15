// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MEDAKA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        assembly: Path,
        medaka_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assembly: file("*.fa.gz"),
    )

    script:
    def args = medaka_args ?: ''
    def prefix = output_prefix ?: id
    """
    medaka_consensus \\
        -t ${task.cpus} \\
        ${args} \\
        -i ${reads} \\
        -d ${assembly} \\
        -o ./

    mv consensus.fasta ${prefix}.fa

    gzip -n ${prefix}.fa

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fa.gz

    """
}
