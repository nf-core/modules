// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DSSP_MKDSSP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdb: Path,
        format: String,
        dssp_mkdssp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dssp: file("*.{dssp,mmcif}"),
    )

    script:
    def args = dssp_mkdssp_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdssp \\
        ${args} \\
        --output-format=${format} \\
        ${pdb} \\
        ${prefix}.${format}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.${format}
    """
}
