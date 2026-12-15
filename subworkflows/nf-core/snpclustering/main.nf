// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BEAGLE5_BEAGLE              } from '../../../modules/nf-core/beagle5/beagle/main'
include { PLINK2_VCF                  } from '../../../modules/nf-core/plink2/vcf/main'
include { PLINK2_PCA                  } from '../../../modules/nf-core/plink2/pca/main'
include { CUSTOM_PCACLUSTERING        } from '../../../modules/nf-core/custom/pcaclustering/main'
include { CUSTOM_CLUSTERMETRICS       } from '../../../modules/nf-core/custom/clustermetrics/main'
include { CUSTOM_CLUSTERVISUALIZATION } from '../../../modules/nf-core/custom/clustervisualization/main'

workflow SNPCLUSTERING {
    take:
    vcf: Channel<VcfSample>
    region: String?
    n_pcs: Integer?
    use_approx: Boolean?
    algorithm: String
    n_clusters: Integer
    dbscan_eps: Float
    dbscan_min_samples: Integer
    args: SnpclusteringArgs

    main:
    imputed = BEAGLE5_BEAGLE(
        vcf.map { r -> r + args + record(region: region) }
    )

    plink = PLINK2_VCF(
        imputed.map { r -> r + args }
    )

    pca = PLINK2_PCA(
        plink.map { r -> r + args + record(npcs: n_pcs, use_approx: use_approx) }
    )

    clustering = CUSTOM_PCACLUSTERING(
        pca.map { r ->
            r + record(
                features: r.evecfile,
                algorithm: algorithm,
                n_clusters: n_clusters,
                dbscan_eps: dbscan_eps,
                dbscan_min_samples: dbscan_min_samples,
            )
        }
    )

    cluster_input = pca
        .join(clustering, by: 'id')
        .map { r -> r + args + record(features: r.evecfile) }

    metrics = CUSTOM_CLUSTERMETRICS(cluster_input)
    visualization = CUSTOM_CLUSTERVISUALIZATION(cluster_input)

    emit:
    samples: Channel<Snpclustering> = imputed
        .map { r -> record(id: r.id, imputed_vcf: r.vcf, beagle_log: r.log) }
        .join(
            plink.map { r -> record(id: r.id, pgen: r.pgen, pvar: r.pvar, psam: r.psam) },
            by: 'id',
        )
        .join(pca.map { r -> record(id: r.id, evecfile: r.evecfile, evfile: r.evfile, pca_log: r.logfile) }, by: 'id')
        .join(clustering.map { r -> record(id: r.id, clusters: r.clusters, cluster_info: r.info) }, by: 'id')
        .join(metrics.map { r -> record(id: r.id, metrics: r.metrics, k_sweep: r.k_sweep, selected: r.selected, metric_plots: r.plots) }, by: 'id')
        .join(visualization, by: 'id')
}

record VcfSample {
    id: String
    vcf: Path
    vcf_index: Path
}

record SnpclusteringArgs {
    beagle5_beagle_args: String?
    plink2_vcf_args: String?
    plink2_pca_args: String?
    custom_clustermetrics_args: String?
    custom_clustervisualization_args: String?
}

record Snpclustering {
    id: String
    imputed_vcf: Path
    beagle_log: Path
    pgen: Path
    pvar: Path
    psam: Path
    evecfile: Path
    evfile: Path
    pca_log: Path
    clusters: Path
    cluster_info: Path
    metrics: Path
    k_sweep: Path
    selected: Path
    metric_plots: Set<Path>
    umap_tsv: Path
    tsne_tsv: Path
    umap_png: Path?
    tsne_png: Path?
}
