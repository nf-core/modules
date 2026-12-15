// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { HMMER_HMMSEARCH                                        } from '../../../modules/nf-core/hmmer/hmmsearch/main'
include { HMMER_FORMATTSV as HMMER_FORMATTSV_TBLOUT              } from '../../../modules/nf-core/hmmer/formattsv/main'
include { HMMER_FORMATTSV as HMMER_FORMATTSV_DOMTBLOUT           } from '../../../modules/nf-core/hmmer/formattsv/main'
include { DUCKDB_TABLE2PARQUET as DUCKDB_TABLE2PARQUET_TBLOUT    } from '../../../modules/nf-core/duckdb/table2parquet/main'
include { DUCKDB_TABLE2PARQUET as DUCKDB_TABLE2PARQUET_DOMTBLOUT } from '../../../modules/nf-core/duckdb/table2parquet/main'
include { HMMER_HMMRANK                                          } from '../../../modules/nf-core/hmmer/hmmrank/main'
include { SEQTK_SUBSEQ                                           } from '../../../modules/nf-core/seqtk/subseq/main'

workflow FASTA_HMMSEARCH_RANK_FASTAS {
    take:
    ch_hmms: Channel<HmmProfile>
    fasta: Value<Path>
    save_domtblout: Boolean
    args: HmmsearchRankArgs

    main:

    ch_hmmsearch = HMMER_HMMSEARCH(
        ch_hmms.combine(seqdb: fasta).map { r ->
            r + args + record(
                hmmfile: r.hmm,
                write_align: false,
                write_target: true,
                write_domain: save_domtblout,
            )
        }
    )

    // Every profile's own table is combined into one, sorted by id for a deterministic order
    ch_formattsv_tblout = ch_hmmsearch
        .map { r -> tuple('rank.tblout', r.id, r.target_summary) }
        .collect()
        .map { rows ->
            def sorted = rows.toSorted { row -> row[1] }
            record(id: 'rank.tblout', labels: sorted.collect { row -> row[1] }.toList(), files: sorted.collect { row -> row[2] }.toList(), format: 'tblout')
        }
    ch_tblout_tsv = HMMER_FORMATTSV_TBLOUT(ch_formattsv_tblout)
    ch_tblout_parquet = DUCKDB_TABLE2PARQUET_TBLOUT(
        ch_tblout_tsv.map { r -> r + args + record(table: r.tsv) }
    )

    // The per-domain tables carry alignment coordinates; only built when requested
    if (save_domtblout) {
        ch_formattsv_domtblout = ch_hmmsearch
            .map { r -> tuple('rank.domtblout', r.id, r.domain_summary) }
            .collect()
            .map { rows ->
                def sorted = rows.toSorted { row -> row[1] }
                record(id: 'rank.domtblout', labels: sorted.collect { row -> row[1] }.toList(), files: sorted.collect { row -> row[2] }.toList(), format: 'domtblout')
            }
        ch_domtblout_tsv = HMMER_FORMATTSV_DOMTBLOUT(ch_formattsv_domtblout)
        ch_domtblout_parquet = DUCKDB_TABLE2PARQUET_DOMTBLOUT(
            ch_domtblout_tsv.map { r -> r + args + record(table: r.tsv) }
        ).map { r -> record(parquet: r.parquet) }
    }
    else {
        ch_domtblout_parquet = channel.value(record(parquet: null))
    }

    ch_hmmrank = HMMER_HMMRANK(
        ch_tblout_parquet.combine(ch_domtblout_parquet).map { r, domtbl ->
            record(id: 'rank', tblout: r.parquet, domtblout: domtbl.parquet)
        }
    )

    // Rank-1 accessions per profile, one filter list file each
    ch_subseq_filter = WRITE_ACCNOS(
        ch_hmmrank.flatMap { r ->
            def top = r.hmmrank.splitCsv(header: true, sep: '\t').findAll { row -> row.rank == '1' }
            top
                .collect { row -> row.profile }
                .toSet()
                .toSorted()
                .collect { profile ->
                    record(id: profile, accnos: top.findAll { row -> row.profile == profile }.collect { row -> row.accno }.toList())
                }
        }
    )

    ch_subseq = SEQTK_SUBSEQ(
        ch_subseq_filter.combine(sequences: fasta).map { f -> f + args }
    )

    emit:
    hmmrank: Value<HmmRanking> = ch_hmmrank
    seqfastas: Channel<ProfileFasta> = ch_subseq
    domain_summary: Channel<ProfileDomains> = ch_hmmsearch.map { r -> record(id: r.id, domain_summary: r.domain_summary) }
}

// One accession list per profile
process WRITE_ACCNOS {
    input:
    record(
        id: String,
        accnos: List<String>
    )

    output:
    record(
        id: id,
        filter_list: file("${id}.txt"),
    )

    script:
    """
    cat > ${id}.txt <<'EOF'
    ${accnos.join('\n')}
    EOF
    """

    stub:
    """
    touch ${id}.txt
    """
}

record HmmProfile {
    id: String
    hmm: Path
}

record HmmsearchRankArgs {
    hmmer_hmmsearch_args: String?
    duckdb_table2parquet_args: String?
    duckdb_table2parquet_args2: String?
    seqtk_subseq_args: String?
}

record HmmRanking {
    id: String
    hmmrank: Path
}

record ProfileFasta {
    id: String
    sequences: Path
}

record ProfileDomains {
    id: String
    domain_summary: Path?
}
