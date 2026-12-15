// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_ADJUSTGRM {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        grm_files: Set<Path>,
        grm_adj: Integer,
        gcta_adjustgrm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        grm_files: files("*_adj.grm.*"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    gcta \\
        --grm ${id} \\
        --grm-adj ${grm_adj} \\
        --make-grm \\
        --out ${prefix}_adj \\
        --thread-num ${task.cpus} \\
        ${gcta_adjustgrm_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_adj.grm.id
    touch ${prefix}_adj.grm.bin
    touch ${prefix}_adj.grm.N.bin
    """
}
