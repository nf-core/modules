// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPATIALCONTINUUMTRANSLATIONAL_GIST {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        spatialcontinuumtranslational_gist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("${prefix}_gist.json", optional: true),
        tsv: file("${prefix}_gist.tsv", optional: true),
    )

    script:
    def args = spatialcontinuumtranslational_gist_args ?: ''
    prefix = output_prefix ?: id
    def format = args ==~ /(?s).*(?:--format|-f)[=\s]+['"]?([a-zA-Z0-9]+)['"]?.*/ ? args.replaceFirst(/(?s).*?(?:--format|-f)[=\s]+['"]?([a-zA-Z0-9]+)['"]?.*/, '$1').toLowerCase() : 'json'
    """
    spatial-continuum-gist \\
        --input "${input}" \\
        --output "${prefix}_gist.${format}" \\
        ${args}
    """

    stub:
    def args = spatialcontinuumtranslational_gist_args ?: ''
    prefix = output_prefix ?: id
    def format = args ==~ /(?s).*(?:--format|-f)[=\s]+['"]?([a-zA-Z0-9]+)['"]?.*/ ? args.replaceFirst(/(?s).*?(?:--format|-f)[=\s]+['"]?([a-zA-Z0-9]+)['"]?.*/, '$1').toLowerCase() : 'json'
    """
    touch "${prefix}_gist.${format}"
    """
}
