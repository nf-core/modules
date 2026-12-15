// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

/*
 * CAT/BAT/RAT: tools for taxonomic classification of contigs and metagenome-assembled genomes (MAGs)
 */

nextflow.enable.types = true

include { CATPACK_ADDNAMES as CATPACK_ADDNAMES_BINS      } from '../../../modules/nf-core/catpack/addnames/main'
include { CATPACK_ADDNAMES as CATPACK_ADDNAMES_CONTIGS   } from '../../../modules/nf-core/catpack/addnames/main'
include { CATPACK_BINS                                   } from '../../../modules/nf-core/catpack/bins/main'
include { CATPACK_CONTIGS                                } from '../../../modules/nf-core/catpack/contigs/main'
include { CATPACK_DOWNLOAD                               } from '../../../modules/nf-core/catpack/download/main'
include { CATPACK_PREPARE                                } from '../../../modules/nf-core/catpack/prepare/main'
include { CATPACK_SUMMARISE as CATPACK_SUMMARISE_BINS    } from '../../../modules/nf-core/catpack/summarise/main'
include { CATPACK_SUMMARISE as CATPACK_SUMMARISE_CONTIGS } from '../../../modules/nf-core/catpack/summarise/main'
include { UNTAR as CAT_DB_UNTAR                          } from '../../../modules/nf-core/untar/main'

workflow FASTA_CLASSIFY_CATPACK {
    take:
    ch_bins: Channel<BinsSample>
    ch_contigs: Channel<ContigsSample>
    ch_cat_db: Channel<CatDb>
    ch_cat_db_download_id: Channel<CatDbDownload>
    run_summarise: Boolean
    bin_suffix: String
    args: CatpackArgs

    main:

    // Database preparation

    // Handle pre-built db: untar if compressed, or use directory directly
    ch_cat_db_kind = ch_cat_db.map { r ->
        def kind = r.db.name.endsWith('.tar.gz') ? 'tar' : r.db.isDirectory() ? 'dir' : null
        if (kind == null) {
            error("Error: A DB was provided to FASTA_CLASSIFY_CATPACK that is not a `.tar.gz` or a directory.")
        }
        record(id: r.id, db: r.db, kind: kind)
    }

    ch_untarred = CAT_DB_UNTAR(
        ch_cat_db_kind.filter { r -> r.kind == 'tar' }.map { r -> r + args + record(archive: r.db) }
    )

    ch_prepared_from_dir = ch_cat_db_kind
        .filter { r -> r.kind == 'dir' }
        .map { r -> record(db: r.db.resolve('db'), taxonomy: r.db.resolve('tax')) }
        .mix(ch_untarred.map { r -> record(db: r.untar.resolve('db'), taxonomy: r.untar.resolve('tax')) })

    // Download and prepare db from scratch if no pre-built db provided
    ch_downloaded = CATPACK_DOWNLOAD(
        ch_cat_db_download_id.map { r -> r + args + record(db: r.db_id) }
    )

    ch_prepared = CATPACK_PREPARE(
        ch_downloaded.map { r -> r + args + record(db_fasta: r.fasta) }
    )

    // Combine db sources - one of these channels will be empty depending on inputs
    // Guard: fail if both ch_cat_db and ch_cat_db_download_id are provided simultaneously
    ch_prepared_from_dir
        .combine(ch_prepared)
        .map { _dir, _prepared ->
            error("Error: Both a pre-built DB and a download ID were provided to FASTA_CLASSIFY_CATPACK! Provide only one via ch_cat_db or ch_cat_db_download_id.")
        }

    // Exactly one source emits; reduce turns that single element into a Value (the guard above rejects both)
    ch_database = ch_prepared_from_dir
        .mix(ch_prepared.map { r -> record(db: r.db, taxonomy: r.taxonomy) })
        .reduce { db, _other -> db }

    // Bin taxonomic classification (optional - skipped when ch_bins is channel.empty())

    ch_bins_classified = CATPACK_BINS(
        ch_bins
            .combine(ch_database)
            .map { r, ref -> r + ref + args + record(database: ref.db, bin_suffix: bin_suffix) }
    )

    ch_bins_named = CATPACK_ADDNAMES_BINS(
        ch_bins_classified.combine(ch_database).map { r, database ->
            record(
                id: r.id,
                input: r.bin2classification,
                taxonomy: database.taxonomy,
                catpack_addnames_args: args.catpack_addnames_bins_args,
            )
        }
    )

    if (run_summarise) {
        ch_bat_summary = CATPACK_SUMMARISE_BINS(
            ch_bins_named.map { r ->
                r + record(
                    classification: r.txt,
                    catpack_summarise_args: args.catpack_summarise_bins_args,
                    output_prefix: "${r.id}_summary",
                )
            }
        )
    }
    else {
        ch_bat_summary = channel.empty()
    }

    // Contig taxonomic classification (optional - skipped when ch_contigs is channel.empty())

    ch_contigs_classified = CATPACK_CONTIGS(
        ch_contigs
            .combine(ch_database)
            .map { r, ref -> r + ref + args + record(contigs: [r.contigs], database: ref.db) }
    )

    ch_contigs_named = CATPACK_ADDNAMES_CONTIGS(
        ch_contigs_classified.combine(ch_database).map { r, database ->
            record(
                id: r.id,
                input: r.contig2classification,
                taxonomy: database.taxonomy,
                catpack_addnames_args: args.catpack_addnames_contigs_args,
            )
        }
    )

    if (run_summarise) {
        ch_contigs_summary = CATPACK_SUMMARISE_CONTIGS(
            ch_contigs_named
                .join(ch_contigs, by: 'id')
                .map { r ->
                    r + record(
                        classification: r.txt,
                        catpack_summarise_args: args.catpack_summarise_contigs_args,
                        output_prefix: "${r.id}_summary",
                    )
                }
        )
    }
    else {
        ch_contigs_summary = channel.empty()
    }

    emit:
    // Upstream's six emits are per-sample; bins and contigs are different samples, so they stay two records
    bins: Channel<BinsClassification> = ch_bins_classified
        .map { r -> record(id: r.id, bin2classification: r.bin2classification) }
        .join(ch_bins_named.map { r -> record(id: r.id, bat_classification: r.txt) }, by: 'id')
        .join(ch_bat_summary.map { r -> record(id: r.id, bat_summary: r.txt) }, by: 'id', remainder: true)
    contigs: Channel<ContigsClassification> = ch_contigs_classified
        .map { r -> record(id: r.id, contig2classification: r.contig2classification) }
        .join(ch_contigs_named.map { r -> record(id: r.id, contigs_classification: r.txt) }, by: 'id')
        .join(ch_contigs_summary.map { r -> record(id: r.id, contigs_summary: r.txt) }, by: 'id', remainder: true)
}

record BinsSample {
    id: String
    bins: Set<Path>
}

record ContigsSample {
    id: String
    contigs: Path
}

record CatDb {
    id: String
    db: Path
}

record CatDbDownload {
    id: String
    db_id: String
}

record CatDatabase {
    db: Path
    taxonomy: Path
}

record CatpackArgs {
    untar_args: String?
    untar_args2: String?
    catpack_download_args: String?
    catpack_prepare_args: String?
    catpack_bins_args: String?
    catpack_addnames_bins_args: String?
    catpack_summarise_bins_args: String?
    catpack_contigs_args: String?
    catpack_addnames_contigs_args: String?
    catpack_summarise_contigs_args: String?
}

record BinsClassification {
    id: String
    bin2classification: Path
    bat_classification: Path
    bat_summary: Path?
}

record ContigsClassification {
    id: String
    contig2classification: Path
    contigs_classification: Path
    contigs_summary: Path?
}
