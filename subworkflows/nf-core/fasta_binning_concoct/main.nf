// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { CONCOCT_CUTUPFASTA           } from '../../../modules/nf-core/concoct/cutupfasta/main'
include { CONCOCT_CONCOCTCOVERAGETABLE } from '../../../modules/nf-core/concoct/concoctcoveragetable/main'
include { CONCOCT_CONCOCT              } from '../../../modules/nf-core/concoct/concoct/main'
include { CONCOCT_MERGECUTUPCLUSTERING } from '../../../modules/nf-core/concoct/mergecutupclustering/main'
include { CONCOCT_EXTRACTFASTABINS     } from '../../../modules/nf-core/concoct/extractfastabins/main'

workflow FASTA_BINNING_CONCOCT {
    take:
    ch_fasta: Channel<ContigFasta>
    ch_bam: Channel<ContigBam>
    args: ConcoctArgs

    main:
    // required to create bedfile due to coverage table
    cutup = CONCOCT_CUTUPFASTA(
        ch_fasta.map { r -> r + args + record(bed: true) }
    )

    cutup_bam = cutup.join(ch_bam, by: 'id', remainder: true)

    cutup_bam.subscribe { r ->
        if (r.fasta == null || r.bam == null) {
            error("FASTA_BINNING_CONCOCT: cut-up contigs and bam files have an unmatched element for id '${r.id}'.")
        }
    }

    coverage = CONCOCT_CONCOCTCOVERAGETABLE(
        cutup_bam.map { r -> r + args + record(bamfiles: r.bam, baifiles: r.bai) }
    )

    coverage_fasta = coverage.join(cutup, by: 'id', remainder: true)

    coverage_fasta.subscribe { r ->
        if (r.tsv == null || r.fasta == null) {
            error("FASTA_BINNING_CONCOCT: coverage table and cut-up contigs have an unmatched element for id '${r.id}'.")
        }
    }

    clustered = CONCOCT_CONCOCT(
        coverage_fasta.map { r -> r + args + record(coverage_file: r.tsv) }
    )

    merged = CONCOCT_MERGECUTUPCLUSTERING(
        clustered.map { r -> r + args }
    )

    bins = CONCOCT_EXTRACTFASTABINS(
        ch_fasta
            .join(merged, by: 'id')
            .map { r -> r + args + record(original_fasta: r.fasta) }
    )

    emit:
    samples: Channel<ConcoctBins> = coverage
        .map { r -> record(id: r.id, coverage_table: r.tsv) }
        .join(
            clustered.map { r ->
                record(
                    id: r.id,
                    original_csv: r.original_data_csv,
                    raw_clustering_csv: r.clustering_csv,
                    pca_original: r.pca_components_csv,
                    pca_transformed: r.pca_transformed_csv,
                )
            },
            by: 'id'
        )
        .join(merged.map { r -> record(id: r.id, cluster_table: r.csv) }, by: 'id')
        .join(bins.map { r -> record(id: r.id, bins: r.fasta) }, by: 'id')
}

record ContigFasta {
    id: String
    fasta: Path
}

record ContigBam {
    id: String
    bam: List<Path>
    bai: Set<Path>
}

record ConcoctArgs {
    concoct_cutupfasta_args: String?
    concoct_concoctcoveragetable_args: String?
    concoct_concoct_args: String?
    concoct_mergecutupclustering_args: String?
    concoct_extractfastabins_args: String?
}

record ConcoctBins {
    id: String
    coverage_table: Path
    original_csv: Path
    raw_clustering_csv: Path
    pca_original: Path
    pca_transformed: Path
    cluster_table: Path
    bins: Path
}
