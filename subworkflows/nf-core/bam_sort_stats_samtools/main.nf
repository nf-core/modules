// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SAMTOOLS_SORT      } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX     } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS } from '../bam_stats_samtools/main'

workflow BAM_SORT_STATS_SAMTOOLS {
    take:
    ch_bam: Channel<BamIn>
    fasta_fai: Value<FastaFai>
    args: SortStatsArgs

    main:
    sorted = SAMTOOLS_SORT(
        ch_bam.combine(fasta_fai).map { r, ref -> r + ref + args }
    )

    sorted_bam = sorted
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam) }

    indexed = SAMTOOLS_INDEX(
        sorted_bam.map { r -> r + args + record(input: r.bam) }
    )

    bam_bai = sorted_bam.join(indexed.map { r -> record(id: r.id, bai: r.index) }, by: 'id')

    // Stats files take the same prefix as the sorted BAM
    stats = BAM_STATS_SAMTOOLS(
        bam_bai.join(ch_bam.map { r -> record(id: r.id, output_prefix: r.output_prefix) }, by: 'id'),
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<SortStats> = bam_bai
        .join(stats, by: 'id')
        .map { r -> record(id: r.id, bam: r.bam, index: r.bai, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats) }
}

record BamIn {
    id: String
    bam: List<Path>
    output_prefix: String?
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record SortStatsArgs {
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record SortStats {
    id: String
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
