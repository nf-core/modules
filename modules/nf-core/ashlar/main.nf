// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ASHLAR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        images: List<Path>,
        opt_dfp: List<Path>?,
        opt_ffp: List<Path>?,
        ashlar_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs images, 'image*/*'
    stageAs opt_dfp, 'dfp*/*'
    stageAs opt_ffp, 'ffp*/*'

    output:
    record(
        id: id,
        tif: file("*.ome.tif"),
    )

    script:
    def args = ashlar_args ?: ''
    def prefix = output_prefix ?: id
    def dfp = opt_dfp ? "--dfp ${opt_dfp.join(' ')}" : ""
    def ffp = opt_ffp ? "--ffp ${opt_ffp.join(' ')}" : ""
    def num_files = images.size()
    def opt_dfp_size = opt_dfp ? opt_dfp.size() : 0
    def opt_ffp_size = opt_ffp ? opt_ffp.size() : 0
    def dfp_validated = (opt_dfp_size == 0 || opt_dfp_size == 1 || opt_dfp_size == num_files) ? true : false
    def ffp_validated = (opt_ffp_size == 0 || opt_ffp_size == 1 || opt_ffp_size == num_files) ? true : false

    if (!dfp_validated) {

        error("Please input only zero, one, or N dfp files, where N is the number of input images")
    }
    if (!ffp_validated) {
        error("Please input only zero, one, or N ffp files, where N is the number of input images")
    }

    """
    export JAVA_TOOL_OPTIONS='-XX:+PerfDisableSharedMem'
    export XDG_CACHE_HOME=.cache
    export MPLCONFIGDIR=.matplotlib

    ashlar \\
        -o ${prefix}.ome.tif \\
        ${images.join(' ')} \\
        ${args} \\
        ${dfp} \\
        ${ffp}

    sed -i -E 's/UUID="urn:uuid:[[:xdigit:]]{8}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{4}-[[:xdigit:]]{12}"/                                                    /g' ${prefix}.ome.tif
    """

    stub:
    def prefix = output_prefix ?: id
    def num_files = images.size()
    def opt_dfp_size = opt_dfp ? opt_dfp.size() : 0
    def opt_ffp_size = opt_ffp ? opt_ffp.size() : 0
    def dfp_validated = (opt_dfp_size == 0 || opt_dfp_size == 1 || opt_dfp_size == num_files) ? true : false
    def ffp_validated = (opt_ffp_size == 0 || opt_ffp_size == 1 || opt_ffp_size == num_files) ? true : false

    if (!dfp_validated) {

        error("Please input only zero, one, or N dfp files, where N is the number of input images")
    }
    if (!ffp_validated) {
        error("Please input only zero, one, or N ffp files, where N is the number of input images")
    }

    """
    export JAVA_TOOL_OPTIONS='-XX:+PerfDisableSharedMem'

    touch ${prefix}.ome.tif
    """
}
