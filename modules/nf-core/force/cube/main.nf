// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FORCE_CUBE {
    tag aoi.simpleName
    label 'process_single'

    container "quay.io/nf-core/force:3.8.01"

    input:
    record(
        id: String,
        aoi: Path,
        datacube_definition: Path,
        shapefile_dbf: Path?,
        shapefile_prj: Path?,
        shapefile_shx: Path?,
        force_cube_args: String?
    )

    stage:
    stageAs datacube_definition, 'mask/datacube-definition.prj'

    output:
    record(
        id: id,
        masks: files('mask/*/*.tif'),
    )

    script:
    def args = force_cube_args ?: ''

    """
    force-cube ${args} -o mask/ ${aoi}
    """

    stub:
    def args = force_cube_args ?: ''
    def baseName = args.contains('-b') && args ==~ /(?s).*-b\s+\S+.*/ ? args.replaceFirst(/(?s).*?-b\s+(\S+).*/, '$1') : aoi.simpleName

    def tile1 = "X0000_Y0000"
    def tile2 = "X0001_Y0000"
    """
    mkdir mask/${tile1} mask/${tile2}
    touch mask/${tile1}/${baseName}.tif mask/${tile2}/${baseName}.tif
    """
}
