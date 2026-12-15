// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_CLUSTERVISUALIZATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        features: Path,
        clusters: Path,
        custom_clustervisualization_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/cluster_viz.py", checkIfExists: true), 'cluster_viz.py'

    output:
    record(
        id: id,
        umap_tsv: file("*.umap.tsv"),
        tsne_tsv: file("*.tsne.tsv"),
        umap_png: file("*.umap.png", optional: true),
        tsne_png: file("*.tsne.png", optional: true),
    )

    script:
    def args = custom_clustervisualization_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./cluster_viz.py '${features.name}' '${clusters.name}' '${prefix}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.umap.tsv
    touch ${prefix}.tsne.tsv
    touch ${prefix}.umap.png
    touch ${prefix}.tsne.png
    """
}
