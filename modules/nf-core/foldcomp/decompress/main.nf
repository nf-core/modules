// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDCOMP_DECOMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fcz: Path,
        foldcomp_decompress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdb: file("{*pdb,*.cif}"),
    )

    script:
    def args = foldcomp_decompress_args ?: ''
    """
    foldcomp \\
        ${args} \\
        decompress \\
        -t ${task.cpus} \\
        ${fcz}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pdb

    """
}
