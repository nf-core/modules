// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { STAR_ALIGN                                                       } from '../../../modules/nf-core/star/align/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_GENOME        } from '../bam_sort_stats_samtools/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_STAR {
    take:
    ch_reads: Channel<ReadsSample>
    index: Value<Path>
    gtf: Value<Path>
    star_ignore_sjdbgtf: Boolean
    fasta_fai: Value<FastaFai>
    transcripts_fasta_fai: Value<FastaFai>
    args: StarArgs

    main:
    aligned = STAR_ALIGN(
        ch_reads
            .combine(index: index)
            .combine(gtf: gtf)
            .map { r ->
                r + record(
                    star_ignore_sjdbgtf: star_ignore_sjdbgtf,
                    star_align_args: args.star_align_args,
                )
            }
    )

    genome_bam = aligned.filter { r -> !r.bam.isEmpty() }

    genome = BAM_SORT_STATS_SAMTOOLS_GENOME(
        genome_bam.map { r -> record(id: r.id, bam: r.bam.toSorted { f -> f.name }, output_prefix: "${r.id}.sorted") },
        fasta_fai,
        args,
    )

    //
    // Only runs when '--quantMode TranscriptomeSAM' is set in args and
    // bam_transcript is populated
    transcript_bam = aligned.filter { r -> r.bam_transcript != null }
    transcript = BAM_SORT_STATS_SAMTOOLS_TRANSCRIPTOME(
        transcript_bam.map { r -> record(id: r.id, bam: [r.bam_transcript], output_prefix: "${r.id}.transcriptome.sorted") },
        transcripts_fasta_fai,
        args,
    )

    emit:
    samples: Channel<StarAligned> = genome_bam
        .join(genome.map { r -> record(id: r.id, sorted_bam: r.bam, index: r.index, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats) }, by: 'id')
        .map { r ->
            record(
                id: r.id,
                orig_bam: r.bam,
                log_final: r.log_final,
                log_out: r.log_out,
                log_progress: r.log_progress,
                bam_sorted: r.bam_sorted,
                fastq: r.fastq,
                tab: r.tab,
                orig_bam_transcript: r.bam_transcript,
                bam: r.sorted_bam,
                index: r.index,
                stats: r.stats,
                flagstat: r.flagstat,
                idxstats: r.idxstats,
            )
        }
    transcript: Channel<StarTranscriptAligned> = transcript
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record StarArgs {
    star_align_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record StarAligned {
    id: String
    orig_bam: Set<Path>
    log_final: Path
    log_out: Path
    log_progress: Path
    bam_sorted: Path?
    fastq: Set<Path>
    tab: Set<Path>
    orig_bam_transcript: Path?
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}

record StarTranscriptAligned {
    id: String
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
