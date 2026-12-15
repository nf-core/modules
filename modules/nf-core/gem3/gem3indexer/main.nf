// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEM3_GEM3INDEXER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gem3_gem3indexer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.gem"),
        info: file("*.info"),
    )

    script:
    def args = gem3_gem3indexer_args ?: ''
    def prefix = output_prefix ?: id
    """
    gem-indexer \\
        -i ${fasta} \\
        -o ${prefix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gem
    touch ${prefix}.info
    """
}
