// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_PCACLUSTERING {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        features: Path,
        algorithm: String,
        n_clusters: Integer,
        dbscan_eps: Float,
        dbscan_min_samples: Integer,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/clustering.py", checkIfExists: true), 'clustering.py'

    output:
    record(
        id: id,
        clusters: file("*.clusters.csv"),
        info: file("*.clustering_info.json"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./clustering.py '${features.name}' '${algorithm}' '${n_clusters}' '${dbscan_eps}' '${dbscan_min_samples}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.clusters.csv
    touch ${prefix}.clustering_info.json
    """
}
