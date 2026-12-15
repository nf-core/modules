// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DRAGMAP_HASHTABLE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    // WARN: Do not update this tool to 1.3.0 until https://github.com/Illumina/DRAGMAP/issues/47 is resolved
    record(
        id: String,
        fasta: Path,
        dragmap_hashtable_args: String?
    )

    output:
    record(
        id: id,
        hashmap: file("dragmap"),
    )

    script:
    """
    mkdir dragmap
    dragen-os \\
        --build-hash-table true \\
        --ht-reference ${fasta} \\
        --output-directory dragmap \\
        ${dragmap_hashtable_args ?: ''} \\
        --ht-num-threads ${task.cpus}
    """

    stub:
    """
    mkdir dragmap
    """
}
