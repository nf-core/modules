// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYLPHTAX_TAXPROF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sylph_results: Path,
        taxonomy: List<Path>,
        sylphtax_taxprof_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        taxprof_output: file("*.sylphmpa"),
    )

    script:
    def args = sylphtax_taxprof_args ?: ''
    def prefix = output_prefix ?: id

    """
    export SYLPH_TAXONOMY_CONFIG="/tmp/config.json"
    sylph-tax \\
        taxprof \\
        ${sylph_results} \\
        ${args} \\
        -t ${taxonomy.join(' ')}

    mv *.sylphmpa ${prefix}.sylphmpa
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.sylphmpa
    """
}
