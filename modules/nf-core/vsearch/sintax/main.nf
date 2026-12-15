// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VSEARCH_SINTAX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        queryfasta: Path,
        db: Path,
        vsearch_sintax_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = vsearch_sintax_args ?: ''
    def prefix = output_prefix ?: id
    """
    vsearch \\
        --sintax ${queryfasta} \\
        --db ${db} \\
        --threads ${task.cpus} \\
        ${args} \\
        --tabbedout ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
