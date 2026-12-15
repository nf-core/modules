// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_BEDTOBIGBED {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        sizes: Path,
        autosql: Path?,
        ucsc_bedtobigbed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bigbed: file("*.bigBed"),
    )

    script:
    def args = ucsc_bedtobigbed_args ?: ''
    def prefix = output_prefix ?: id
    def as_option = autosql ? "-as=${autosql}" : ""
    """
    bedToBigBed \\
        ${bed} \\
        ${sizes} \\
        ${as_option} \\
        ${args} \\
        ${prefix}.bigBed

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bigBed
    """
}
