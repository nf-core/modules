// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANGSD_REALSFS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pop1_saf_idx: Path,
        pop1_saf_pos: Path,
        pop1_saf: Path,
        pop2_saf_idx: Path?,
        pop2_saf_pos: Path?,
        pop2_saf: Path?,
        pop2_id: String?,
        angsd_realsfs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: sfs_id,
        sfs: file("*.sfs"),
    )

    script:
    def args = angsd_realsfs_args ?: ''
    def is_2d = pop2_id ? true : false
    sfs_id = is_2d ? "${id}_${pop2_id}" : id
    def pop2_input = is_2d ? "${pop2_saf_idx}" : ''
    def prefix = output_prefix ?: sfs_id

    """
    realSFS \\
        ${pop1_saf_idx} \\
        ${pop2_input} \\
        ${args} \\
        > ${prefix}.sfs
    """

    stub:
    def is_2d = pop2_id ? true : false
    sfs_id = is_2d ? "${id}_${pop2_id}" : id
    def prefix = output_prefix ?: sfs_id
    """
    touch ${prefix}.sfs
    """
}
