// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { AUTOCYCLER_COMPRESS } from '../../../modules/nf-core/autocycler/compress/main'
include { AUTOCYCLER_CLUSTER  } from '../../../modules/nf-core/autocycler/cluster/main'
include { AUTOCYCLER_TRIM     } from '../../../modules/nf-core/autocycler/trim/main'
include { AUTOCYCLER_RESOLVE  } from '../../../modules/nf-core/autocycler/resolve/main'
include { AUTOCYCLER_COMBINE  } from '../../../modules/nf-core/autocycler/combine/main'

workflow FASTA_CONSENSUS_AUTOCYCLER {
    take:
    ch_grouped_contigs: Channel<GroupedContigs>
    args: AutocyclerArgs

    main:
    compressed = AUTOCYCLER_COMPRESS(
        ch_grouped_contigs.map { r -> r + args }
    )

    clustered = AUTOCYCLER_CLUSTER(
        compressed.map { r -> r + args }
    )

    // One record per cluster, with the cluster id (its directory name) in the id
    clusters = clustered.flatMap { r ->
        def gfas = r.clusters.toSorted { f -> f.parent.name }
        gfas.collect { gfa ->
            record(
                id: "${r.id}_${gfa.parent.name}",
                sample_id: r.id,
                cluster: gfa.parent.name,
                count: gfas.size(),
                gfa: gfa,
            )
        }
    }

    // Trim and resolve name their outputs <sample>_<cluster>, which is the record id
    trimmed = AUTOCYCLER_TRIM(
        clusters.map { r -> r + args + record(output_prefix: r.id) }
    )

    resolved = AUTOCYCLER_RESOLVE(
        trimmed.map { r -> r + args + record(output_prefix: r.id) }
    )

    // Group clusters per sample, ignoring cluster id
    assembly_clusters = resolved.join(clusters, by: 'id', remainder: true)

    assembly_clusters.subscribe { r ->
        if (r.resolved == null || r.sample_id == null) {
            error("FASTA_CONSENSUS_AUTOCYCLER: resolved clusters and cluster input have an unmatched element for id '${r.id}'.")
        }
    }

    combined = AUTOCYCLER_COMBINE(
        assembly_clusters
            .map { r -> tuple(r.sample_id, r.count, record(resolved: r.resolved)) }
            .groupBy()
            .map { key, items -> record(id: key, clusters: items.collect { i -> i.resolved }.toSorted { f -> f.name }) }
            .map { r -> r + args }
    )

    emit:
    samples: Channel<ConsensusAssembly> = combined.map { r ->
        record(id: r.id, consensus_assembly: r.fasta, consensus_assembly_graph: r.gfa)
    }
}

record GroupedContigs {
    id: String
    assemblies: Set<Path>
}

record AutocyclerArgs {
    autocycler_compress_args: String?
    autocycler_cluster_args: String?
    autocycler_trim_args: String?
    autocycler_resolve_args: String?
    autocycler_combine_args: String?
}

record ConsensusAssembly {
    id: String
    consensus_assembly: Path
    consensus_assembly_graph: Path
}
