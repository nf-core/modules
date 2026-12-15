// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYLPH_SKETCHGENOMES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: List<Path>,
        sylph_sketchgenomes_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'genomes/'

    output:
    record(
        id: id,
        syldb: file('*.syldb'),
    )

    script:
    def args = sylph_sketchgenomes_args ?: ''
    def prefix = output_prefix ?: id
    """
    find -L genomes/ -type f > genomes.txt

    sylph sketch \\
        -t ${task.cpus} \\
        ${args} \\
        --gl genomes.txt \\
        -o ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    def args = sylph_sketchgenomes_args ?: ''
    """
    echo "${args}"
    touch ${prefix}.syldb
    """
}
