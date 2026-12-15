// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMCOPY_MAPCOUNTER {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bigwig: Path,
        hmmcopy_mapcounter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wig: file("*.wig"),
    )

    script:
    def args = hmmcopy_mapcounter_args ?: ''
    def prefix = output_prefix ?: "${id}_map"
    """
    mapCounter \
        ${args} \
        ${bigwig} > ${prefix}.wig
    """

    stub:
    def prefix = output_prefix ?: "${id}_map"
    """
    touch ${prefix}.wig
    """
}
