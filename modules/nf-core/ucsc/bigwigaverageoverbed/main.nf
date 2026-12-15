// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_BIGWIGAVERAGEOVERBED {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bigwig: Path,
        ucsc_bigwigaverageoverbed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tab: file("*.tab"),
    )

    script:
    def args = ucsc_bigwigaverageoverbed_args ?: ''
    def prefix = output_prefix ?: id
    // BUG: bigWigAverageOverBed cannot handle ensembl seqlevels style
    """
    bigWigAverageOverBed \\
        ${args} \\
        ${bigwig} \\
        ${bed} \\
        ${prefix}.tab
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tab

    """
}
