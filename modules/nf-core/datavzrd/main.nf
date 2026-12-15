// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DATAVZRD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        config_file: Path,
        files: Set<Path>,
        datavzrd_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file(prefix, type: 'dir'),
    )

    script:
    def args = datavzrd_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir "${prefix}"
    datavzrd \\
        ${args} \\
        "${config_file}" \\
        --output "${prefix}" \\
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    mkdir ${prefix}/static
    mkdir ${prefix}/network
    mkdir ${prefix}/network/data
    mkdir ${prefix}/network/plots
    touch ./${prefix}/index.html
    touch ./${prefix}/static/bootstrap.min.css
    touch ./${prefix}/static/bootstrap-select.min.css
    touch ./${prefix}/static/bootstrap-table.min.css
    touch ./${prefix}/static/bootstrap-table-fixed-columns.min.css
    touch ./${prefix}/static/bundle.js
    touch ./${prefix}/static/datavzrd.css
    touch ./${prefix}/network/index_1.html
    touch ./${prefix}/network/config.js
    touch ./${prefix}/network/functions.js
    touch ./${prefix}/network/heatmap.js
    touch ./${prefix}/network/data/data_1.js
    touch ./${prefix}/network/plots/plot_0.js
    """
}
