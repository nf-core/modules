// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAVEN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        raven_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta.gz"),
        gfa: file("*.gfa.gz"),
    )

    script:
    def args = raven_args ?: ''
    def prefix = output_prefix ?: id
    """
    # run tool
    raven \\
        -t ${task.cpus} \\
        --graphical-fragment-assembly ${prefix}.gfa \\
        ${args} \\
        ${reads.join(' ')} | \\
        gzip -c > ${prefix}.fasta.gz

    # compress assembly graph
    gzip -c ${prefix}.gfa > ${prefix}.gfa.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fasta.gz
    echo "" | gzip > ${prefix}.gfa.gz
    """
}
