// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// UMI-based deduplication with umicollapse, then index and samtools stats, flagstat and idxstats

nextflow.enable.types = true

include { UMICOLLAPSE        } from '../../../modules/nf-core/umicollapse/main'
include { SAMTOOLS_INDEX     } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS } from '../bam_stats_samtools/main'

workflow BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE {
    take:
    ch_bam_bai: Channel<BamBai>
    args: DedupStatsArgs

    main:
    // umicollapse in bam mode (thus hardcode mode to 'bam')
    deduped = UMICOLLAPSE(
        ch_bam_bai.map { r ->
            r + args + record(input: r.bam, mode: 'bam', output_prefix: "${r.id}.dedup")
        }
    )

    deduped_bam = deduped
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam, log: r.log) }

    indexed = SAMTOOLS_INDEX(
        deduped_bam.map { r -> r + args + record(input: r.bam) }
    )

    bam_bai_dedup = deduped_bam.join(indexed.map { r -> record(id: r.id, bai: r.index) }, by: 'id')

    stats = BAM_STATS_SAMTOOLS(
        bam_bai_dedup,
        channel.value(record([:])),
        args,
    )

    emit:
    samples: Channel<DedupStats> = bam_bai_dedup
        .join(stats, by: 'id')
        .map { r ->
            record(id: r.id, bam: r.bam, index: r.bai, dedup_stats: r.log, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats)
        }
}

record BamBai {
    id: String
    bam: Path
    bai: Path
}

record DedupStatsArgs {
    umicollapse_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record DedupStats {
    id: String
    bam: Path
    index: Path
    dedup_stats: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
