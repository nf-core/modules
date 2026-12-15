// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEM2_GEMINDEXER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gem2_gemindexer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.gem"),
        log: file("*.log"),
    )

    script:
    def args = gem2_gemindexer_args ?: ''
    def prefix = output_prefix ?: id
    """
    gem-indexer \\
        -i ${fasta} \\
        -o ${prefix} \\
        --threads ${task.cpus} \\
        --mm-tmp-prefix ./tmp \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gem
    touch ${prefix}.log
    """
}
