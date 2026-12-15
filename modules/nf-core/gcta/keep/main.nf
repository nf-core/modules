// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_KEEP {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        grm_files: Set<Path>,
        keep_file: Path,
        gcta_keep_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        filtered_grm: files("${prefix}.grm.*"),
    )

    script:
    prefix = output_prefix ?: "${id}_keep"
    """
    gcta \\
        --grm ${id} \\
        --keep ${keep_file} \\
        --make-grm \\
        --out ${prefix} \\
        --thread-num ${task.cpus} \\
        ${gcta_keep_args ?: ''}
    """

    stub:
    prefix = output_prefix ?: "${id}_keep"
    """
    touch ${prefix}.grm.id
    touch ${prefix}.grm.bin
    touch ${prefix}.grm.N.bin
    """
}
