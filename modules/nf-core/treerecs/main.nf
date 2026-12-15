// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TREERECS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genetree: Path,
        speciestree: Path,
        treerecs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rectree: file("*.xml"),
    )

    script:
    def args = treerecs_args ?: ''
    def prefix = output_prefix ?: id
    """
    treerecs \\
        ${args} \\
        --genetree ${genetree} \\
        --speciestree ${speciestree} \\
        --outdir treerecs_tmp \\
        --output-format recphyloxml \\
        --force \\
        --parallelize

    mv treerecs_tmp/*.xml ${prefix}.recphylo.xml
    """

    stub:
    def args = treerecs_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.recphylo.xml
    """
}
