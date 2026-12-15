// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IMC2MC {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        txtfile: Path,
        imc2mc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tif: file("*.tif"),
    )

    script:
    def args = imc2mc_args ?: ''
    def prefix = output_prefix ?: id
    """
    imc2mc \\
        -i ${txtfile} \\
        -o "${prefix}.tif" \\
        ${args}

    sed -i -E 's/UUID="urn:uuid:[[:xdigit:]]{8}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{12}"/                                                    /g' ${prefix}.tif
    """

    stub:
    def args = imc2mc_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.tif
    """
}
