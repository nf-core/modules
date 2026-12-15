// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVTOOLS_VCFTOBEDPE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        svtools_vcftobedpe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedpe: file("*.bedpe"),
    )

    script:
    def args = svtools_vcftobedpe_args ?: ""
    def prefix = output_prefix ?: id
    """
    svtools vcftobedpe \\
        ${args} \\
        --input ${vcf} \\
        --output ${prefix}.bedpe \\
        --tempdir ./tmp
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bedpe
    """
}
