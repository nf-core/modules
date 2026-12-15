// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHIGEIFINDER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqs: List<Path>,
        shigeifinder_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = shigeifinder_args ?: ''
    def prefix = output_prefix ?: id
    """
    shigeifinder \\
        ${args} \\
        --output ${prefix}.tsv \\
        -t ${task.cpus} \\
        -i ${seqs.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
