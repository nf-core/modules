// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE_CHUNK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        region: String,
        glimpse_chunk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        chunk_chr: file("*.txt"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    GLIMPSE_chunk \\
        ${glimpse_chunk_args ?: ''} \\
        --input ${input} \\
        --region ${region} \\
        --thread ${task.cpus} \\
        --output ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.txt
    """
}
