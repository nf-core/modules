// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAYSOR_SEGFREE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        transcripts: Path,
        config: Path,
        baysor_segfree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        ncvs: file("${prefix}_ncvs.loom"),
    )

    script:
    def args = baysor_segfree_args ?: ''
    prefix = output_prefix ?: id

    """
    export JULIA_NUM_THREADS=${task.cpus}

    baysor \\
        segfree \\
        ${transcripts} \\
        --config ${config} \\
        --output ${prefix}_ncvs.loom \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}_ncvs.loom"
    """
}
