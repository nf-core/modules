// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BWAMETH_ALIGN                                 } from '../../../modules/nf-core/bwameth/align/main'
include { PARABRICKS_FQ2BAMMETH                         } from '../../../modules/nf-core/parabricks/fq2bammeth/main'
include { SAMTOOLS_SORT                                 } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_ALIGNMENTS   } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FLAGSTAT                             } from '../../../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_STATS                                } from '../../../modules/nf-core/samtools/stats/main'
include { PICARD_MARKDUPLICATES                         } from '../../../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_DEDUPLICATED } from '../../../modules/nf-core/samtools/index/main'

workflow FASTQ_ALIGN_DEDUP_BWAMETH {
    take:
    ch_reads: Channel<ReadsSample>
    fasta_fai: Value<FastaFai>
    bwameth_index: Value<Path>
    skip_deduplication: Boolean
    use_gpu: Boolean               // whether to use GPU or CPU for bwameth alignment
    args: BwamethArgs

    main:
    /*
     * Align with bwameth
     */
    ch_align_input = ch_reads
        .combine(fasta: fasta_fai.map { ref -> ref.fasta })
        .combine(index: bwameth_index)
        .map { r -> r + args }
    if (use_gpu) {
        /*
         * Align with parabricks GPU enabled fq2bammeth implementation of bwameth
         */
        ch_alignment = PARABRICKS_FQ2BAMMETH(ch_align_input).map { r ->
            record(id: r.id, bam: [r.bam])
        }
    }
    else {
        /*
         * Align with CPU version of bwameth
         */
        ch_alignment = BWAMETH_ALIGN(ch_align_input).map { r ->
            record(id: r.id, bam: [r.bam])
        }
    }

    /*
     * Sort raw output BAM
     */
    sorted = SAMTOOLS_SORT(
        ch_alignment.combine(fasta_fai).map { r, ref -> r + ref + args }
    )

    ch_sorted = sorted
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam) }

    /*
     * Run samtools index on alignment
     */
    indexed = SAMTOOLS_INDEX_ALIGNMENTS(
        ch_sorted.map { r ->
            record(id: r.id, input: r.bam, samtools_index_args: args.samtools_index_alignments_args)
        }
    )

    ch_alignment_bai = ch_sorted.join(indexed.map { r -> record(id: r.id, bai: r.index) }, by: 'id')

    /*
     * Run samtools flagstat
     */
    ch_samtools_flagstat = SAMTOOLS_FLAGSTAT(
        ch_alignment_bai
    )

    /*
     * Run samtools stats
     */
    ch_samtools_stats = SAMTOOLS_STATS(
        ch_alignment_bai
            .combine(fasta_fai)
            .map { r, ref -> r + ref + args + record(input: r.bam, input_index: r.bai) }
    )

    if (!skip_deduplication) {
        /*
         * Run Picard MarkDuplicates
         */
        deduplicated = PICARD_MARKDUPLICATES(
            ch_sorted
                .combine(fasta_fai)
                .map { r, ref ->
                    r + ref + args + record(reads: r.bam, output_prefix: "${r.id}.markdup")
                }
        )

        ch_deduplicated = deduplicated
            .filter { r -> r.bam != null }
            .map { r -> record(id: r.id, bam: r.bam) }

        /*
         * Run samtools index on deduplicated alignment
         */
        indexed_dedup = SAMTOOLS_INDEX_DEDUPLICATED(
            ch_deduplicated.map { r ->
                record(id: r.id, input: r.bam, samtools_index_args: args.samtools_index_deduplicated_args)
            }
        )

        ch_final = ch_deduplicated.join(indexed_dedup.map { r -> record(id: r.id, bai: r.index) }, by: 'id')
        ch_picard_metrics = deduplicated.map { r -> record(id: r.id, metrics: r.metrics) }
    }
    else {
        ch_final = ch_alignment_bai
        ch_picard_metrics = channel.empty()
    }

    emit:
    samples: Channel<BwamethAligned> = ch_final
    qc: Channel<BwamethQc> = ch_samtools_flagstat.join(ch_samtools_stats, by: 'id')
    picard_metrics: Channel<BwamethMetrics> = ch_picard_metrics
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record FastaFai {
    fasta: Path
    fai: Path?
}

record BwamethArgs {
    bwameth_align_args: String?
    samtools_args: String?
    parabricks_fq2bammeth_args: String?
    samtools_sort_args: String?
    samtools_index_alignments_args: String?
    samtools_stats_args: String?
    picard_markduplicates_args: String?
    samtools_index_deduplicated_args: String?
}

record BwamethAligned {
    id: String
    bam: Path
    bai: Path
}

record BwamethQc {
    id: String
    flagstat: Path
    stats: Path
}

record BwamethMetrics {
    id: String
    metrics: Path
}
