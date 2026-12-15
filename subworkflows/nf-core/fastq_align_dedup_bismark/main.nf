// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BISMARK_ALIGN                } from '../../../modules/nf-core/bismark/align/main'
include { BISMARK_DEDUPLICATE          } from '../../../modules/nf-core/bismark/deduplicate/main'
include { SAMTOOLS_SORT                } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX               } from '../../../modules/nf-core/samtools/index/main'
include { BISMARK_METHYLATIONEXTRACTOR } from '../../../modules/nf-core/bismark/methylationextractor/main'
include { BISMARK_COVERAGE2CYTOSINE    } from '../../../modules/nf-core/bismark/coverage2cytosine/main'
include { BISMARK_REPORT               } from '../../../modules/nf-core/bismark/report/main'
include { BISMARK_SUMMARY              } from '../../../modules/nf-core/bismark/summary/main'

workflow FASTQ_ALIGN_DEDUP_BISMARK {
    take:
    ch_reads: Channel<ReadsSample>
    reference: Value<BismarkReference>
    skip_deduplication: Boolean
    cytosine_report: Boolean           // whether the run coverage2cytosine
    args: BismarkArgs

    main:
    /*
     * Align with bismark
     */
    ch_align = BISMARK_ALIGN(
        ch_reads
            .combine(reference)
            .map { r, ref -> r + ref + args + record(index: ref.bismark_index) }
    )

    ch_aligned = ch_align
        .join(ch_reads, by: 'id')
        .map { r -> record(id: r.id, single_end: r.single_end, bam: r.bam, align_report: r.report) }

    if (skip_deduplication) {
        ch_alignments = ch_aligned.map { r -> r + record(dedup_report: null) }
    }
    else {
        /*
         * Run deduplicate_bismark
         */
        ch_dedup = BISMARK_DEDUPLICATE(
            ch_aligned.map { r -> r + args }
        )

        ch_alignments = ch_aligned
            .join(ch_dedup.map { r -> record(id: r.id, dedup_bam: r.bam, dedup_report: r.report) }, by: 'id')
            .map { r ->
                record(id: r.id, single_end: r.single_end, bam: r.dedup_bam, align_report: r.align_report, dedup_report: r.dedup_report)
            }
    }

    /*
     * MODULE: Run samtools sort on aligned or deduplicated bam
     */
    ch_sorted = SAMTOOLS_SORT(
        ch_alignments.combine(reference).map { r, ref ->
            r + ref + args + record(
                bam: [r.bam],
                index_format: '',
                output_prefix: "${r.id}.sorted",
            )
        }
    )

    /*
     * MODULE: Run samtools index on aligned or deduplicated bam
     */
    ch_index = SAMTOOLS_INDEX(
        ch_sorted.map { r -> r + args + record(input: r.bam) }
    )

    /*
     * Run bismark_methylation_extractor
     */
    ch_methylation = BISMARK_METHYLATIONEXTRACTOR(
        ch_alignments
            .combine(reference)
            .map { r, ref -> r + args + record(index: ref.bismark_index) }
    )

    /*
     * Run bismark coverage2cytosine
     */
    if (cytosine_report) {
        ch_cytosine = BISMARK_COVERAGE2CYTOSINE(
            ch_methylation
                .combine(reference)
                .map { r, ref ->
                    r + ref + args + record(coverage_file: r.coverage, index: ref.bismark_index)
                }
        )
    }
    else {
        ch_cytosine = channel.empty()
    }

    /*
     * Generate bismark sample reports
     */
    ch_methylation_reports = ch_methylation.map { r ->
        record(id: r.id, splitting_report: r.report, mbias: r.mbias)
    }

    ch_alignments_methylation = ch_alignments.join(ch_methylation_reports, by: 'id')

    ch_report = BISMARK_REPORT(
        ch_alignments_methylation.map { r -> r + args }
    )

    /*
     * Generate bismark summary report
     */
    ch_report_files = ch_alignments_methylation
        .join(ch_aligned.map { r -> record(id: r.id, aligned_bam: r.bam) }, by: 'id')

    ch_summary = BISMARK_SUMMARY(
        ch_report_files.collect().map { rs ->
            record(
                id: 'bismark_summary',
                bam: rs.collect { r -> r.aligned_bam.name }.toSorted(),
                align_report: rs.collect { r -> r.align_report }.toSet(),
                dedup_report: rs.collect { r -> r.dedup_report }.findAll { d -> d != null }.toSet(),
                splitting_report: rs.collect { r -> r.splitting_report }.toSet(),
                mbias: rs.collect { r -> r.mbias }.toSet(),
            )
        }
    )

    samples = ch_sorted
        .map { r -> record(id: r.id, bam: r.bam) }
        .join(ch_index, by: 'id')
        .join(ch_aligned.map { r -> record(id: r.id, bam_aligned: r.bam) }, by: 'id')
        .join(
            ch_methylation.map { r ->
                record(
                    id: r.id,
                    methylation_bedgraph: r.bedgraph,
                    methylation_calls: r.methylation_calls,
                    methylation_coverage: r.coverage,
                    methylation_report: r.report,
                    methylation_mbias: r.mbias,
                )
            },
            by: 'id'
        )
        .join(ch_report.map { r -> record(id: r.id, bismark_report: r.report) }, by: 'id')

    emit:
    samples: Channel<BismarkSample> = samples
    coverage2cytosine: Channel<Coverage2cytosine> = ch_cytosine
    bismark_summary: Value<BismarkSummary> = ch_summary
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record BismarkReference {
    fasta: Path
    fai: Path?
    bismark_index: Path
    bwamem3_index: Path?
}

record BismarkArgs {
    bismark_align_args: String?
    bismark_deduplicate_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    bismark_methylationextractor_args: String?
    bismark_coverage2cytosine_args: String?
    bismark_report_args: String?
}

record BismarkSample {
    id: String
    bam: Path?
    index: Path
    bam_aligned: Path
    methylation_bedgraph: Path
    methylation_calls: Set<Path>
    methylation_coverage: Path
    methylation_report: Path
    methylation_mbias: Path
    bismark_report: Set<Path>
}

record Coverage2cytosine {
    id: String
    coverage: Path?
    report: Path
    summary: Path
}

record BismarkSummary {
    id: String
    summary: Set<Path>
}
