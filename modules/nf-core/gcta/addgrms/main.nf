// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GCTA_ADDGRMS {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mgrm_file: Path,
        grm_files: Set<Path>,
        gcta_addgrms_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        combined_grm: files("*.grm.*"),
    )

    script:
    def args = gcta_addgrms_args ?: ''
    def prefix = output_prefix ?: id
    """
    gcta \\
        --mgrm ${mgrm_file} \\
        --make-grm \\
        --out ${prefix} \\
        --thread-num ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.grm.id
    touch ${prefix}.grm.bin
    touch ${prefix}.grm.N.bin
    """
}
