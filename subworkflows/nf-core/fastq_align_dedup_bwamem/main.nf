// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BAM_SORT_STATS_SAMTOOLS       } from '../bam_sort_stats_samtools/main'
include { FASTQ_ALIGN_BWA               } from '../fastq_align_bwa/main'
include { PICARD_ADDORREPLACEREADGROUPS } from '../../../modules/nf-core/picard/addorreplacereadgroups/main'
include { PICARD_MARKDUPLICATES         } from '../../../modules/nf-core/picard/markduplicates/main'
include { PARABRICKS_FQ2BAM             } from '../../../modules/nf-core/parabricks/fq2bam/main'
include { SAMTOOLS_INDEX                } from '../../../modules/nf-core/samtools/index/main'

workflow FASTQ_ALIGN_DEDUP_BWAMEM {
    take:
    ch_reads: Channel<ReadsSample>
    fasta_fai: Value<FastaFai>
    bwamem_index: Value<Path>
    skip_deduplication: Boolean
    use_gpu: Boolean                  // whether to use GPU accelerated alignment
    output_fmt: String                // output format for parabricks fq2bam (e.g., 'bam' or 'cram')
    interval_file: Value<List<Path>?>
    known_sites: Value<KnownSites>
    args: DedupBwamemArgs

    main:
    /*
     * Align with parabricks GPU enabled fq2bam implementation of bwa-mem
     */
    if (use_gpu) {
        // PARABRICKS_FQ2BAM does not use fai
        fq2bam = PARABRICKS_FQ2BAM(
            ch_reads
                .combine(ref: fasta_fai)
                .combine(index: bwamem_index)
                .combine(intervals: interval_file)
                .combine(known_sites)
                .map { r, ks ->
                    r + r.ref + args + record(
                        known_sites: ks.sites,
                        known_sites_index: ks.index,
                        output_fmt: output_fmt,
                    )
                }
        )

        fq2bam_bam = fq2bam
            .filter { r -> r.bam != null }
            .map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.sorted") }

        alignment = BAM_SORT_STATS_SAMTOOLS(
            fq2bam_bam,
            fasta_fai,
            args,
        )
    }
    else {
        aligned = FASTQ_ALIGN_BWA(
            ch_reads,
            bwamem_index,
            true,
            fasta_fai,
            args,
        )
        alignment = aligned.map { r -> record(id: r.id, bam: r.bam, index: r.index, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats) }
    }

    if (skip_deduplication) {
        result = alignment.map { r -> r + record(picard_metrics: null) }
    }
    else {
        /*
         * Run Picard AddOrReplaceReadGroups to add read group (RG) to reads in bam file
         */
        with_rg = PICARD_ADDORREPLACEREADGROUPS(
            alignment
                .combine(fasta_fai)
                .map { r, ref ->
                    r + ref + args + record(reads: r.bam, output_prefix: "${r.id}.rg")
                }
        )

        /*
         * Run Picard MarkDuplicates to mark duplicates
         */
        marked = PICARD_MARKDUPLICATES(
            with_rg
                .filter { r -> r.bam != null }
                .combine(fasta_fai)
                .map { r, ref ->
                    r + ref + args + record(reads: r.bam, output_prefix: "${r.id}.markdup")
                }
        )

        marked_bam = marked.filter { r -> r.bam != null }

        /*
         * Run samtools index on deduplicated alignment
         */
        marked_index = SAMTOOLS_INDEX(
            marked_bam.map { r ->
                record(id: r.id, input: r.bam, samtools_index_args: args.samtools_index_dedup_args)
            }
        )

        result = marked_bam
            .join(marked_index, by: 'id')
            .join(alignment.map { r -> record(id: r.id, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats) }, by: 'id')
            .map { r -> record(id: r.id, bam: r.bam, index: r.index, stats: r.stats, flagstat: r.flagstat, idxstats: r.idxstats, picard_metrics: r.metrics) }
    }

    emit:
    samples: Channel<DedupBwamemAligned> = result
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

record KnownSites {
    sites: List<Path>?
    index: List<Path>?
}

record DedupBwamemArgs {
    parabricks_fq2bam_args: String?
    bwa_mem_args: String?
    samtools_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
    picard_addorreplacereadgroups_args: String?
    picard_markduplicates_args: String?
    samtools_index_dedup_args: String?
}

record DedupBwamemAligned {
    id: String
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
    picard_metrics: Path?
}
