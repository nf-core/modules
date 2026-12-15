// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_EXTRACTOVERLAPPINGFRAGMENTS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        target_bed: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
    )

    script:
    prefix = output_prefix ?: "${id}.subset"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    gridss_extract_overlapping_fragments \\
        --workingdir '.' \\
        --targetbed  ${target_bed}  \\
        --output ${prefix}.bam \\
        ${bam}
    """

    stub:
    prefix = output_prefix ?: "${id}.subset"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    """
}
