// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { MMSEQS_CREATEDB  } from '../../../modules/nf-core/mmseqs/createdb/main'
include { MMSEQS_DATABASES } from '../../../modules/nf-core/mmseqs/databases/main'
include { MMSEQS_TAXONOMY  } from '../../../modules/nf-core/mmseqs/taxonomy/main'
include { MMSEQS_CREATETSV } from '../../../modules/nf-core/mmseqs/createtsv/main'

workflow MMSEQS_CONTIG_TAXONOMY {
    take:
    contigs: Channel<ContigSample>
    mmseqs_databases: Path?        // local mmseqs2 database; downloaded when null
    databases_id: String?          // mmseqs2 database id to download when no local database is given
    args: ContigTaxonomyArgs

    main:
    if (mmseqs_databases != null) {
        ch_mmseqs_db = channel.value(mmseqs_databases)
    }
    else {
        ch_mmseqs_db = MMSEQS_DATABASES(
            args + record(id: databases_id, database: databases_id)
        ).map { r -> r.database }
    }

    ch_querydb = MMSEQS_CREATEDB(
        contigs.map { r -> r + args + record(sequence: r.contigs) }
    )

    ch_taxdb = MMSEQS_TAXONOMY(
        ch_querydb
            .combine(db_target: ch_mmseqs_db)
            .map { r -> r + args + record(db_query: r.db) }
    )

    ch_taxdb_query = ch_taxdb.join(ch_querydb, by: 'id')

    ch_tsv = MMSEQS_CREATETSV(
        ch_taxdb_query.map { r -> r + args + record(db_result: r.db_taxonomy, db_target: r.db) }
    )

    ch_taxonomy = ch_tsv
        .join(ch_taxdb_query, by: 'id')
        .map { r ->
            record(id: r.id, taxonomy: r.tsv, db_taxonomy: r.db_taxonomy, db_contig: r.db)
        }

    emit:
    taxonomy: Channel<ContigTaxonomy> = ch_taxonomy
    db_mmseqs: Value<Path> = ch_mmseqs_db
}

record ContigSample {
    id: String
    contigs: Path
}

record ContigTaxonomyArgs {
    mmseqs_createdb_args: String?
    mmseqs_databases_args: String?
    mmseqs_taxonomy_args: String?
    find_args: String?
    find_args2: String?
    mmseqs_createtsv_args: String?
    mmseqs_createtsv_args2: String?
    mmseqs_createtsv_args3: String?
    mmseqs_createtsv_args4: String?
}

record ContigTaxonomy {
    id: String
    taxonomy: Path
    db_taxonomy: Path
    db_contig: Path
}
