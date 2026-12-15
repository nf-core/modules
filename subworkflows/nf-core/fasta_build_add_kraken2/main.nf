// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { KRAKEN2_ADD   } from '../../../modules/nf-core/kraken2/add/main'
include { KRAKEN2_BUILD } from '../../../modules/nf-core/kraken2/build/main'

workflow FASTA_BUILD_ADD_KRAKEN2 {
    take:
    ch_fasta: Channel<FastaSet>
    taxonomy: Value<Taxonomy>
    cleanintermediate: Boolean
    custom_seqid2taxid: Value<CustomSeqid>
    args: BuildAddKraken2Args

    main:
    added = KRAKEN2_ADD(
        ch_fasta
            .combine(tax: taxonomy)
            .combine(custom_seqid2taxid)
            .map { r, custom -> r + r.tax + custom + args }
    )

    built = KRAKEN2_BUILD(
        added.map { r -> r + args + record(cleaning: cleanintermediate) }
    )

    emit:
    db: Channel<KrakenDb> = built.map { r ->
        record(
            id: r.id,
            db: r.db,
            k2d_files: r.db_separated[0],
            map_files: r.db_separated[1],
            added_files: r.db_separated[2],
            taxonomy_files: r.db_separated[3],
        )
    }
}

record FastaSet {
    id: String
    fasta: List<Path>
}

record Taxonomy {
    taxonomy_names: Path
    taxonomy_nodes: Path
    accession2taxid: Set<Path>
}

record CustomSeqid {
    seqid2taxid: Path?
}

record BuildAddKraken2Args {
    kraken2_add_args: String?
    kraken2_build_args: String?
}

record KrakenDb {
    id: String
    db: Path
    k2d_files: Set<Path>
    map_files: Path?
    added_files: Set<Path>
    taxonomy_files: Set<Path>
}
