// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { VCLUST_PREFILTER } from '../../../modules/nf-core/vclust/prefilter/main'
include { VCLUST_ALIGN     } from '../../../modules/nf-core/vclust/align/main'
include { VCLUST_CLUSTER   } from '../../../modules/nf-core/vclust/cluster/main'

workflow FASTA_VCLUST_PREFILTER_ALIGN_CLUSTER {
    take:
    ch_fasta: Channel<FastaSample>
    save_alignment: Boolean
    metric: String?
    tani: Float?
    gani: Float?
    ani: Float?
    args: VclustArgs

    main:
    ch_prefilter = VCLUST_PREFILTER(
        ch_fasta.map { r -> r + args }
    )

    ch_align = VCLUST_ALIGN(
        ch_fasta
            .join(ch_prefilter, by: 'id')
            .map { r -> r + args + record(filter: r.txt, save_alignment: save_alignment) }
    )

    ch_cluster = VCLUST_CLUSTER(
        ch_align.map { r -> r + args + record(metric: metric, tani: tani, gani: gani, ani: ani) }
    )

    emit:
    clusters: Channel<VclustClusters> = ch_cluster
        .join(ch_fasta.map { r -> record(id: r.id, fasta: r.fasta) }, by: 'id')
        .join(ch_align.map { r -> record(id: r.id, ids: r.ids, alignment: r.aln) }, by: 'id')
        .map { r -> record(id: r.id, fasta: r.fasta, clusters: r.clusters, alignment: r.alignment, ids: r.ids) }
}

record FastaSample {
    id: String
    fasta: Path
}

record VclustArgs {
    vclust_prefilter_args: String?
    vclust_align_args: String?
    vclust_cluster_args: String?
}

record VclustClusters {
    id: String
    fasta: Path
    clusters: Path
    alignment: Path?
    ids: Path
}
