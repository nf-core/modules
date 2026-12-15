// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// UMI-tools dedup, index BAM file and run samtools stats, flagstat and idxstats

nextflow.enable.types = true

include { UMITOOLS_DEDUP                           } from '../../../modules/nf-core/umitools/dedup/main'
include { SAMTOOLS_INDEX                           } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_PRIMARY   } from '../../../modules/nf-core/samtools/view/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_PRIMARY } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS                       } from '../bam_stats_samtools/main'

workflow BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS {
    take:
    ch_bam_bai: Channel<BamBai>
    get_dedup_stats: Boolean
    primary_only: Boolean
    args: DedupStatsArgs

    main:

    // Optionally filter to primary alignments before deduplication
    if (primary_only) {
        primary = SAMTOOLS_VIEW_PRIMARY(
            ch_bam_bai.map { r ->
                r + record(
                    input: r.bam,
                    index: r.bai,
                    samtools_view_args: args.samtools_view_primary_args,
                    output_prefix: "${r.id}.primary",
                )
            }
        )

        primary_bam = primary
            .filter { r -> r.bam != null }
            .map { r -> record(id: r.id, bam: r.bam) }

        primary_index = SAMTOOLS_INDEX_PRIMARY(
            primary_bam.map { r ->
                record(id: r.id, input: r.bam, samtools_index_args: args.samtools_index_primary_args)
            }
        )

        ch_dedup_input = primary_bam
            .join(primary_index.map { r -> record(id: r.id, bai: r.index) }, by: 'id')
            .join(ch_bam_bai.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
    }
    else {
        ch_dedup_input = ch_bam_bai
    }

    // UMI-tools dedup
    deduped = UMITOOLS_DEDUP(
        ch_dedup_input.map { r ->
            r + args + record(get_output_stats: get_dedup_stats, output_prefix: "${r.id}.dedup")
        }
    )

    indexed = SAMTOOLS_INDEX(
        deduped.map { r -> r + args + record(input: r.bam) }
    )

    bam_bai_dedup = deduped.join(indexed.map { r -> record(id: r.id, bai: r.index) }, by: 'id')

    stats = BAM_STATS_SAMTOOLS(bam_bai_dedup, channel.value(record([:])), args)

    emit:
    samples: Channel<DedupStats> = bam_bai_dedup
        .join(stats, by: 'id')
        .map { r ->
            record(
                id: r.id,
                bam: r.bam,
                deduplog: r.log,
                tsv_edit_distance: r.tsv_edit_distance,
                tsv_per_umi: r.tsv_per_umi,
                tsv_umi_per_position: r.tsv_umi_per_position,
                index: r.bai,
                stats: r.stats,
                flagstat: r.flagstat,
                idxstats: r.idxstats,
            )
        }
}

record BamBai {
    id: String
    single_end: Boolean
    bam: Path
    bai: Path
}

record DedupStatsArgs {
    samtools_view_primary_args: String?
    samtools_index_primary_args: String?
    umitools_dedup_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record DedupStats {
    id: String
    bam: Path
    deduplog: Path
    tsv_edit_distance: Path?
    tsv_per_umi: Path?
    tsv_umi_per_position: Path?
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
