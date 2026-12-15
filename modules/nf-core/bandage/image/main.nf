// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BANDAGE_IMAGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        bandage_image_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: file('*.png'),
        svg: file('*.svg'),
    )

    script:
    def args = bandage_image_args ?: ''
    def prefix = output_prefix ?: id

    def gfa_input = gfa.name.endsWith('.gz') ? gfa.name.replaceFirst(/\.gz$/, '') : gfa.name
    def decompress = gfa.name.endsWith('.gz') ? "zcat ${gfa} > ${gfa_input}" : ""
    def cleanup = gfa.name.endsWith('.gz') ? "rm ${gfa_input}" : ""
    """
    ${decompress}

    Bandage image ${gfa_input} ${prefix}.png ${args}
    Bandage image ${gfa_input} ${prefix}.svg ${args}

    ${cleanup}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.png
    touch ${prefix}.svg
    """
}
