// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Mark duplicates with picard, then index and run samtools stats, flagstat and idxstats

nextflow.enable.types = true

include { PICARD_MARKDUPLICATES } from '../../../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_INDEX        } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS    } from '../bam_stats_samtools/main'

workflow BAM_MARKDUPLICATES_PICARD {
    take:
    ch_reads: Channel<ReadsIn>
    fasta_fai: Value<FastaFai>
    args: MarkduplicatesPicardArgs

    main:
    // output_prefix keeps the output from having the same name as the input
    marked = PICARD_MARKDUPLICATES(
        ch_reads
            .combine(fasta_fai)
            .map { r, ref -> r + ref + args + record(output_prefix: "${r.id}.md") }
    )

    // Each sample produces either a bam or a cram
    markdup = marked
        .filter { r -> r.bam != null || r.cram != null }
        .map { r -> record(id: r.id, reads: r.bam ?: r.cram) }

    indexed = SAMTOOLS_INDEX(
        markdup.map { r -> r + args + record(input: r.reads) }
    )

    reads_index = markdup.join(indexed.map { r -> record(id: r.id, bai: r.index) }, by: 'id')

    stats = BAM_STATS_SAMTOOLS(
        reads_index.map { r -> r + record(bam: r.reads) },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<MarkduplicatesPicard> = marked
        .join(indexed, by: 'id')
        .join(stats.map { r -> record(id: r.id, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats) }, by: 'id')
        .map { r ->
            record(
                id: r.id,
                bam: r.bam,
                cram: r.cram,
                metrics: r.metrics,
                index: r.index,
                stats: r.stats,
                flagstat: r.flagstat,
                idxstats: r.idxstats,
            )
        }
}

record ReadsIn {
    id: String
    reads: Path
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record MarkduplicatesPicardArgs {
    picard_markduplicates_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record MarkduplicatesPicard {
    id: String
    bam: Path?
    cram: Path?
    metrics: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
