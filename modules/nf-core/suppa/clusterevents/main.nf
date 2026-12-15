// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUPPA_CLUSTEREVENTS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        dpsi: Path,
        psivec: Path,
        significance_threshold: Float?,
        dpsi_threshold: Float?,
        maximum_distance: Float?,
        metric: String?,
        separation: Float?,
        min_number_events: Integer?,
        groups: String,
        clustering_method: String?,
        suppa_clusterevents_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clustvec: file("*.clustvec"),
    )

    script:
    def args = suppa_clusterevents_args ?: ''
    def prefix = output_prefix ?: id
    def sig_threshold_arg = significance_threshold ? "--sig-threshold ${significance_threshold}" : ''
    def dpsi_threshold_arg = dpsi_threshold ? "--dpsi-threshold ${dpsi_threshold}" : ''
    def eps_arg = maximum_distance ? "--eps ${maximum_distance}" : ''
    if (metric && !["euclidean", "manhattan", "cosine"].contains(metric)) {
        error("Invalid metric: ${metric}. Must be one of: euclidean, manhattan, cosine")
    }
    def metric_arg = metric ? "--metric ${metric}" : ''
    def separation_arg = separation ? "--separation ${separation}" : ''
    def min_pts_arg = min_number_events ? "--min-pts ${min_number_events}" : ''
    if (clustering_method && !["DBSCAN", "OPTICS"].contains(clustering_method)) {
        error("Invalid clustering method: ${clustering_method}. Must be one of: DBSCAN, OPTICS")
    }
    def clustering_arg = clustering_method ? "--clustering ${clustering_method}" : ''

    if (clustering_method == 'optics' && !separation) {
        error("The 'optics' clustering method requires the '--separation' parameter to be set.")
    }

    """
    cp -L ${dpsi} local_${dpsi}
    cp -L ${psivec} local_${psivec}

    suppa.py \\
        clusterEvents \\
        --dpsi local_${dpsi} \\
        --psivec local_${psivec} \\
        ${sig_threshold_arg} \\
        ${dpsi_threshold_arg} \\
        ${eps_arg} \\
        ${metric_arg} \\
        ${separation_arg} \\
        ${min_pts_arg} \\
        --groups ${groups} \\
        ${clustering_arg} \\
        ${args} \\
        --output ${prefix}
    """

    stub:
    def args = suppa_clusterevents_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ./${prefix}.clustvec
    """
}
