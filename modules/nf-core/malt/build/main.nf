// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MALT_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        gff: Path?,
        mapping_db: Path,
        map_type: String,
        malt_build_args: String?
    )

    stage:
    stageAs fastas, 'fa_folder/'

    output:
    record(
        id: id,
        index: file("malt_index/", type: 'dir'),
        log: file("malt-build.log"),
    )

    script:
    def args = malt_build_args ?: ''
    def igff = gff ? "-igff ${gff}" : ""
    """
    INDEX=`find -L . \\( -name '*.db' -o -name '*.abin' \\) -type f`
    echo \$INDEX
    malt-build \\
        ${args} \\
        -v \\
        --input fa_folder/ \\
        ${igff} \\
        -d 'malt_index/' \\
        -t ${task.cpus} \\
        -${map_type} \$INDEX |& tee malt-build.log
    """

    stub:
    """
    touch malt-build.log
    mkdir malt_index/
    touch malt_index/index0.idx
    touch malt_index/ref.{db,idx,inf}
    touch malt_index/table0.{db,idx}
    touch malt_index/taxonomy.{idx,map,tre}
    """
}
