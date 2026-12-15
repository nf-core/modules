// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEMMI_CIF2JSON {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cif: Path,
        gemmi_cif2json_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
    )

    script:
    def args = gemmi_cif2json_args ?: ''
    def prefix = output_prefix ?: id
    """
    gemmi \\
        cif2json \\
            ${args} \\
            ${cif} \\
            ${prefix}.json
    """

    stub:
    def args = gemmi_cif2json_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.json
    """
}
