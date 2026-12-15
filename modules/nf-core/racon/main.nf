// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RACON {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        assembly: Path,
        paf: Path,
        racon_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        improved_assembly: file('*_assembly_consensus.fasta.gz'),
    )

    script:
    def args = racon_args ?: ''
    def prefix = output_prefix ?: id
    """
    racon -t "${task.cpus}" \\
        "${reads}" \\
        "${paf}" \\
        ${args} \\
        "${assembly}" > \\
        ${prefix}_assembly_consensus.fasta

    gzip -n ${prefix}_assembly_consensus.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_assembly_consensus.fasta.gz
    """
}
