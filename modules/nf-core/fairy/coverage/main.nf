// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAIRY_COVERAGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sketches: List<Path>,
        contigs: Path,
        fairy_coverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coverage: file("${prefix}.tsv"),
    )

    script:
    def args = fairy_coverage_args ?: ''
    prefix = output_prefix ?: id
    """
    fairy coverage \\
        ${sketches.join(' ')} \\
        ${contigs} \\
        -t ${task.cpus} \\
        -o ${prefix}.tsv \\
        ${args}
    """

    stub:
    def args = fairy_coverage_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"

    touch ${prefix}.tsv
    """
}
