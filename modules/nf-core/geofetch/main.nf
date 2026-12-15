// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEOFETCH {
    tag geo_accession
    label 'process_low'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        geo_accession: String,
        geofetch_args: String?
    )

    output:
    record(
        id: id,
        samples: tuple(geo_accession, files("${geo_accession}/*.CEL.gz")),
    )

    script:
    def args = geofetch_args ?: ''
    """
    geofetch \\
        -i \\
        ${geo_accession} \\
        --processed \\
        -g . \\
        ${args}
    """

    stub:

    """
    mkdir -p ${geo_accession}
    echo "" | gzip > ${geo_accession}/foo.CEL.gz
    """
}
