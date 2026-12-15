// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { MMSEQS_CREATEDB  } from '../../../modules/nf-core/mmseqs/createdb/main'
include { MMSEQS_CLUSTER   } from '../../../modules/nf-core/mmseqs/cluster/main'
include { MMSEQS_LINCLUST  } from '../../../modules/nf-core/mmseqs/linclust/main'
include { MMSEQS_CREATETSV } from '../../../modules/nf-core/mmseqs/createtsv/main'

workflow MMSEQS_FASTA_CLUSTER {
    take:
    sequences: Channel<SequenceSample>
    clustering_tool: String
    args: MmseqsArgs

    main:
    ch_db = MMSEQS_CREATEDB(
        sequences.map { r -> r + args }
    )

    if (clustering_tool == 'cluster') {
        ch_cluster = MMSEQS_CLUSTER(
            ch_db.map { r ->
                r + args + record(db_input: r.db, find_args: args.mmseqs_cluster_find_args)
            }
        )
    }
    else if (clustering_tool == 'linclust') {
        ch_cluster = MMSEQS_LINCLUST(
            ch_db.map { r ->
                r + args + record(db_input: r.db, find_args: args.mmseqs_linclust_find_args)
            }
        )
    }
    else {
        error("Unknown clustering_tool '${clustering_tool}': expected 'linclust' or 'cluster'")
    }

    ch_tsv = MMSEQS_CREATETSV(
        ch_db
            .join(ch_cluster, by: 'id')
            .map { r ->
                r + args + record(db_result: r.db_cluster, db_query: r.db, db_target: r.db)
            }
    )

    emit:
    clusters: Channel<ClusteredSequences> = sequences.join(ch_tsv.map { r -> record(id: r.id, clusters: r.tsv) }, by: 'id')
}

record SequenceSample {
    id: String
    sequence: Path
}

record MmseqsArgs {
    mmseqs_createdb_args: String?
    mmseqs_cluster_args: String?
    mmseqs_cluster_find_args: String?
    mmseqs_linclust_args: String?
    mmseqs_linclust_find_args: String?
    mmseqs_createtsv_args: String?
    mmseqs_createtsv_args2: String?
    mmseqs_createtsv_args3: String?
    mmseqs_createtsv_args4: String?
}

record ClusteredSequences {
    id: String
    sequence: Path
    clusters: Path
}
