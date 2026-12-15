// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOMER_POS2BED {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        peaks: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    prefix = output_prefix ?: id
    """
    pos2bed.pl ${peaks} > ${prefix}.bed
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
