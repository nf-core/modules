// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLAME {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        clame_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta", optional: true),
        bins: file("*.binning"),
        fm: file("*.fm9"),
        index: file("*.index"),
        links: file("*.links"),
        result: file("*.result"),
    )

    script:
    def args = clame_args ?: ''
    def prefix = output_prefix ?: id
    """
    clame \\
        ${args} \\
        -nt ${task.cpus} \\
        -multiFasta ${fasta} \\
        -output ${prefix} || test -f ${prefix}.binning
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.binning
    touch ${prefix}.fm9
    touch ${prefix}.index
    touch ${prefix}.links
    touch ${prefix}.result
    """
}
