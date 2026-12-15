// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GUNC_MERGECHECKM {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gunc_file: Path,
        checkm_file: Path,
        gunc_mergecheckm_args: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = gunc_mergecheckm_args ?: ''
    """
    gunc \\
        merge_checkm \\
        ${args} \\
        -g ${gunc_file} \\
        -c ${checkm_file} \\
        -o .
    """

    stub:
    """
    touch gunc_merge_checkm.tsv
    """
}
