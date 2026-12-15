// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MACSYFINDER_SEARCH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        proteins: Path,
        models: Path,
        model_names: String?,
        macsyfinder_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}/*"),
        hmmer: file("${prefix}/hmmer_results", type: 'dir', optional: true),
        stdout: file("${prefix}/macsyfinder.out", optional: true),
        stderr: file("${prefix}/macsyfinder.err", optional: true),
        summary: file("${prefix}/all_systems.tsv", optional: true),
        best_solutions: files("${prefix}/all_best_solutions*", optional: true),
    )

    script:
    def args = macsyfinder_search_args ?: ''
    prefix = output_prefix ?: id
    def model_arg = model_names ? "--models ${model_names}" : ""
    """
    macsyfinder \\
        --sequence-db ${proteins} \\
        --models-dir ${models} \\
        ${model_arg} \\
        --out-dir ${prefix} \\
        --worker ${task.cpus} \\
        ${args} \\
        2>| >( tee macsyfinder.err >&2 ) \\
        | tee macsyfinder.out

    mv macsyfinder.err ${prefix}/
    mv macsyfinder.out ${prefix}/
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/macsyfinder.err
    touch ${prefix}/macsyfinder.out
    touch ${prefix}/all_systems.tsv
    touch ${prefix}/all_best_solutions.txt
    """
}
