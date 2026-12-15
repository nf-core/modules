// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEOQUERY_GETGEO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        querygse: String,
        geoquery_getgeo_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/getgeo.R", checkIfExists: true), 'getgeo.R'

    output:
    record(
        id: id,
        rds: file("*.rds"),
        expression: file("*matrix.tsv"),
        annotation: file("*annotation.tsv"),
    )

    script:
    """
    ./getgeo.R '${querygse}' '${geoquery_getgeo_args ?: ''}' '${output_prefix ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.rds
    touch ${prefix}.matrix.tsv
    touch ${prefix}.annotation.tsv
    """
}
