// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPOTIFLOW {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/spotiflow:0.5.7--c7eb617591164164'

    input:
    record(
        id: String,
        image_2d: Path,
        spotiflow_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        spots: file("*.csv"),
    )

    script:
    def args = spotiflow_args ?: ''
    """
    spotiflow-predict \\
        ${image_2d} \\
        --out-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    """
}
