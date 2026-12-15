// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENSEMBLVEP_FILTERVEP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        feature_file: Path?,
        extension: String?,
        ensemblvep_filtervep_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.${extension}"),
    )

    script:
    def args = ensemblvep_filtervep_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = extension ?: "vcf"
    """
    filter_vep \\
        ${args} \\
        --input_file ${input} \\
        --output_file ${prefix}.${suffix} \\
        --only_matched
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = extension ?: "vcf"
    """
    touch ${prefix}.${suffix}
    """
}
