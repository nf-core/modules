// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SKANI_DIST {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path,
        reference: Path,
        reference_id: String,
        skani_dist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dist: file("${prefix}.tsv"),
    )

    script:
    def args = skani_dist_args ?: ''
    prefix = output_prefix ?: "${id}_${reference_id}"
    """
    skani \\
        dist \\
            -q ${query} \\
            -r ${reference} \\
            -o ${prefix}.tsv \\
            -t ${task.cpus} \\
            ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
