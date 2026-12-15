// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FORCE_TILEEXTENT {
    tag aoi.simpleName
    label 'process_single'
    stageInMode 'copy' // needed by the module to work properly when aoi is a shapefile

    container "quay.io/nf-core/force:3.8.01"

    input:
    record(
        id: String,
        aoi: Path,
        datacube_definition: Path,
        shapefile_dbf: Path?,
        shapefile_prj: Path?,
        shapefile_shx: Path?
    )

    stage:
    stageAs datacube_definition, 'tmp/datacube-definition.prj'

    output:
    record(
        id: id,
        tile_allow: file("tile_allow.txt"),
    )

    script:
    """
    force-tile-extent -d tmp/ -a tile_allow.txt ${aoi}
    rm -r tmp
    """

    stub:
    """
    touch tile_allow.txt
    """
}
