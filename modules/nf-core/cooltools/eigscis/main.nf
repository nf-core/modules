// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLTOOLS_EIGSCIS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: Path,
        bed: Path?,
        cooltools_eigscis_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        result: files("*compartment*"),
        bigwig: file("*.bw", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    def phasing_track = bed ? "--phasing-track ${bed}" : ""
    """
    cooltools \\
        eigs-cis ${cooltools_eigscis_args ?: ''} \\
        ${phasing_track} \\
        -o ${prefix}_compartments.bed ${cool}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_compartments.bed
    """
}
