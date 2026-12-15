// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SKANI_SEARCH {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path,
        sketch_dir: Path,
        skani_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        search: file("${prefix}.tsv"),
    )

    script:
    def args = skani_search_args ?: ''
    prefix = output_prefix ?: id
    """
    skani \\
        search \\
            ${query} \\
            -d ${sketch_dir} \\
            -t ${task.cpus} \\
            -o ${prefix}.tsv \\
            ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
