// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_CLUSTERMETRICS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        features: Path,
        clusters: Path,
        custom_clustermetrics_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/cluster_metrics.py", checkIfExists: true), 'cluster_metrics.py'

    output:
    record(
        id: id,
        metrics: file("*.metrics.tsv"),
        k_sweep: file("*.k_sweep.csv"),
        selected: file("*.selected.json"),
        plots: files("*.png", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./cluster_metrics.py '${features.name}' '${clusters.name}' '${prefix}' '${custom_clustermetrics_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.metrics.tsv
    touch ${prefix}.k_sweep.csv
    touch ${prefix}.selected.json
    touch ${prefix}.elbow.png
    touch ${prefix}.silhouette.png
    touch ${prefix}.davies_bouldin.png
    touch ${prefix}.calinski_harabasz.png
    touch ${prefix}.k_distance.png
    """
}
