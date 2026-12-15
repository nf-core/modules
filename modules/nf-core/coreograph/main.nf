// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COREOGRAPH {
    tag id
    label 'process_single'

    container "docker.io/labsyspharm/unetcoreograph:2.2.9"

    input:
    record(
        id: String,
        image: Path,
        coreograph_args: String?
    )

    output:
    record(
        id: id,
        cores: file("*[0-9]*.tif"),
        masks: file("masks/*.tif"),
        tma_map: file("TMA_MAP.tif"),
        centroids: file("centroidsY-X.txt"),
    )

    script:
    def args = coreograph_args ?: ''

    """
    export MPLCONFIGDIR=\$PWD

    python /app/UNetCoreograph.py \\
        --imagePath ${image} \\
        --outputPath . \\
        ${args}
    """

    stub:
    """
    touch 1.tif
    mkdir -p masks
    touch masks/1_mask.tif
    touch TMA_MAP.tif
    touch centroidsY-X.txt
    """
}
