// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_GRMCUTOFF {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        grm_files: Set<Path>,
        cutoff: String,
        gcta_grmcutoff_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        grm_files: files("${prefix}.grm.*"),
        keep_file: file("${prefix}.grm.id"),
    )

    script:
    def args = gcta_grmcutoff_args ?: ''
    prefix = output_prefix ?: "${id}_grmcutoff"
    """
    gcta \\
        --grm ${id} \\
        --grm-cutoff ${cutoff} \\
        --make-grm \\
        --out ${prefix} \\
        --thread-num ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_grmcutoff"
    """
    touch ${prefix}.grm.id
    touch ${prefix}.grm.bin
    touch ${prefix}.grm.N.bin
    """
}
