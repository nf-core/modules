// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BACKSUB {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        image: Path,
        markerfile: Path,
        backsub_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        backsub_tif: file("*.ome.tif"),
        markerout: file("*.csv"),
    )

    script:
    def args = backsub_args ?: ''
    def prefix = output_prefix ?: id
    if ("${image}" == "${prefix}.ome.tif") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    backsub \
        --input ${image} \
        --markers ${markerfile} \
        --output "${prefix}.ome.tif" \
        --marker-output "${prefix}.csv" \
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.ome.tif"
    touch "${prefix}.csv"
    """
}
