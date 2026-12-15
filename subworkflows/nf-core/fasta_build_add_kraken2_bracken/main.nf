// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { KRAKEN2_ADD   } from '../../../modules/nf-core/kraken2/add/main'
include { KRAKEN2_BUILD } from '../../../modules/nf-core/kraken2/build/main'
include { BRACKEN_BUILD } from '../../../modules/nf-core/bracken/build/main'

workflow FASTA_BUILD_ADD_KRAKEN2_BRACKEN {
    take:
    ch_fasta: Channel<FastaSet>
    taxonomy: Value<Taxonomy>
    cleanintermediates: Boolean
    custom_seqid2taxid: Value<CustomSeqid>
    runbrackenbuild: Boolean
    args: BuildAddKraken2BrackenArgs

    main:
    if (cleanintermediates && runbrackenbuild) {
        error("Cannot perform Kraken2 cleanup and build Bracken database. Bracken requires intermediate files")
    }

    added = KRAKEN2_ADD(
        ch_fasta
            .combine(tax: taxonomy)
            .combine(custom_seqid2taxid)
            .map { r, custom -> r + r.tax + custom + args }
    )

    built = KRAKEN2_BUILD(
        added.map { r -> r + args + record(cleaning: cleanintermediates) }
    )

    if (runbrackenbuild) {
        bracken = BRACKEN_BUILD(
            built.map { r ->
                r + args + record(
                    k2d: r.db_separated[0],
                    map: r.db_separated[1],
                    library: r.db_separated[2],
                    taxonomy: r.db_separated[3],
                    database_kraken: [].toSet(),
                )
            }
        )
        final_db = bracken.map { r ->
            record(
                id: r.id,
                db: r.db,
                bracken_files: r.db_separated[0],
                k2d_files: r.db_separated[1],
                map_files: r.db_separated[2],
                added_files: r.db_separated[3],
                taxonomy_files: r.db_separated[4],
            )
        }
    }
    else {
        final_db = built.map { r ->
            record(
                id: r.id,
                db: r.db,
                bracken_files: null,
                k2d_files: r.db_separated[0],
                map_files: r.db_separated[1] == null ? [].toSet() : [r.db_separated[1]].toSet(),
                added_files: r.db_separated[2],
                taxonomy_files: r.db_separated[3],
            )
        }
    }

    emit:
    db: Channel<BrackenDb> = final_db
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

record BuildAddKraken2BrackenArgs {
    kraken2_add_args: String?
    kraken2_build_args: String?
    bracken_build_args: String?
}

record BrackenDb {
    id: String
    db: Path
    bracken_files: Set<Path>?
    k2d_files: Set<Path>
    map_files: Set<Path>
    added_files: Set<Path>
    taxonomy_files: Set<Path>
}
