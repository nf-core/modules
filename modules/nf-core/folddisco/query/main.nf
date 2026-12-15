// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDDISCO_QUERY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdb: Path,
        index: Path,
        structures: Set<Path>,
        query: String,
        folddisco_query_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs structures, 'structures/*'

    output:
    record(
        id: id,
        results: file("${prefix}.tsv"),
    )

    script:
    prefix = output_prefix ?: id
    """
    folddisco \\
        query \\
        --pdb ${pdb} \\
        --query ${query} \\
        --index ${index}/${index} \\
        --output ${prefix}.tsv \\
        --threads ${task.cpus} \\
        ${folddisco_query_args ?: ''}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
