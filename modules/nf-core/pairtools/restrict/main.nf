// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_RESTRICT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pairs: Path,
        frag: Path,
        pairtools_restrict_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        restrict: file("*.pairs.gz"),
    )

    script:
    def args = pairtools_restrict_args ?: ''
    def prefix = output_prefix ?: id
    """
    pairtools \\
        restrict \\
        -f ${frag} \\
        ${args} \\
        -o ${prefix}.pairs.gz \\
        ${pairs}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.pairs.gz
    """
}
