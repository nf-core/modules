// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENMOD_ANNOTATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_vcf: Path,
        genmod_annotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_annotate.vcf"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    genmod \\
        annotate \\
        ${genmod_annotate_args ?: ''} \\
        --outfile ${prefix}_annotate.vcf \\
        ${input_vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_annotate.vcf
    """
}
