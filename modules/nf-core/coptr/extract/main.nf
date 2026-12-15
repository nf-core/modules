// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COPTR_EXTRACT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Set<Path>,
        coptr_extract_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bam, "bamfolder/*"

    output:
    record(
        id: id,
        coverage: files("*.pkl"),
    )

    script:
    def args = coptr_extract_args ?: ''

    """
    coptr \\
        extract \\
        ${args} \\
        bamfolder/ \\
        .

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pkl
    """
}
