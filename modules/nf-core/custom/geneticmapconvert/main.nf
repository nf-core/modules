// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_GENETICMAPCONVERT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        chr: String?,
        map_file: Path,
        custom_geneticmapconvert_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/geneticmapconvert.R", checkIfExists: true), 'geneticmapconvert.R'

    output:
    record(
        id: id,
        glimpse_map: file("${prefix}.glimpse.map"),
        plink_map: file("${prefix}.plink.map"),
        stitch_map: file("${prefix}.stitch.map"),
        minimac_map: file("${prefix}.minimac.map"),
        session_info: file("${prefix}.R_sessionInfo.log"),
    )

    script:
    prefix = output_prefix ?: id
    def args = custom_geneticmapconvert_args ?: ''
    """
    ./geneticmapconvert.R '${prefix}' '${map_file.name}' '${chr ?: "null"}' '${args}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.glimpse.map
    touch ${prefix}.plink.map
    touch ${prefix}.stitch.map
    touch ${prefix}.minimac.map
    touch ${prefix}.eagle.map
    touch ${prefix}.R_sessionInfo.log
    """
}
