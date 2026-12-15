// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBTK_PBINDEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path
    )

    output:
    record(
        id: id,
        pbi: file("*.pbi"),
    )

    script:
    """
    pbindex \\
        -j ${task.cpus} \\
        ${bam}
    """

    stub:
    """
    touch ${bam}.pbi
    """
}
