// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_MAKEBKSPARSE {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        grm_files: Set<Path>,
        cutoff: String,
        gcta_makebksparse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sparse_grm_files: files("*_sp.grm.*"),
    )

    script:
    def args = gcta_makebksparse_args ?: ''
    def prefix = output_prefix ?: id
    def dense_prefix = id
    def sparse_prefix = "${prefix}_sp"
    """
    gcta \\
        --grm ${dense_prefix} \\
        --make-bK-sparse ${cutoff} \\
        --out ${sparse_prefix} \\
        --thread-num ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def sparse_prefix = "${prefix}_sp"
    """
    touch ${sparse_prefix}.grm.id
    touch ${sparse_prefix}.grm.sp
    """
}
