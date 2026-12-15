// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Align reads with bwa-mem3 (plain, bisulfite/EM-seq `--meth` or TAPS `--meth=taps`, set via the bwamem3_mem_args),
// coordinate-sort and index, optionally mark duplicates (Picard MarkDuplicates or dupblaster), and collect samtools stats

nextflow.enable.types = true

include { BWAMEM3_MEM           } from '../../../modules/nf-core/bwamem3/mem/main'
include { DUPBLASTER            } from '../../../modules/nf-core/dupblaster/main'
include { MAKO                  } from '../../../modules/nf-core/mako/main'
include { PICARD_MARKDUPLICATES } from '../../../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_INDEX        } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS    } from '../bam_stats_samtools/main'

workflow FASTQ_ALIGN_DEDUP_BWAMEM3 {
    take:
    reads: Channel<ReadsSample>
    fasta_fai: Value<FastaFai>
    bwamem3_index: Value<Path>
    skip_deduplication: Boolean
    dedup_tool: String
    args: AlignDedupArgs

    main:
    if (!skip_deduplication && !(dedup_tool in ['picard', 'dupblaster'])) {
        error("FASTQ_ALIGN_DEDUP_BWAMEM3: dedup_tool must be 'picard' or 'dupblaster', got '${dedup_tool}'")
    }
    def use_dupblaster = !skip_deduplication && dedup_tool == 'dupblaster'

    // dupblaster needs query-grouped input, so the aligner output goes to it unsorted
    aligned = BWAMEM3_MEM(
        reads
            .combine(index: bwamem3_index)
            .combine(fasta: fasta_fai.map { ref -> ref.fasta })
            .map { r ->
                r + record(
                    sort_bam: !use_dupblaster,
                    index_format: use_dupblaster ? null : 'bai',
                    bwamem3_mem_args: args.bwamem3_mem_args,
                    samtools_args: args.samtools_args,
                )
            }
    )

    alignment = aligned.map { r -> record(id: r.id, bam: r.aligned, index: r.index) }
    picard_metrics = channel.empty()
    dupblaster_metrics = channel.empty()

    if (use_dupblaster) {
        // output_prefix keeps each output from having the same name as its input
        deduped = DUPBLASTER(
            alignment.map { r -> r + args + record(output_prefix: "${r.id}.dupblaster") }
        )
        made = MAKO(
            deduped.map { r -> r + args + record(output_prefix: "${r.id}.mako") }
        )
        alignment = made.map { r -> record(id: r.id, bam: r.bam, index: r.bai) }
        dupblaster_metrics = deduped.map { r -> record(id: r.id, dupblaster_metrics: r.metrics) }
    }
    else if (!skip_deduplication) {
        marked = PICARD_MARKDUPLICATES(
            alignment
                .combine(fasta_fai)
                .map { r, ref ->
                    r + ref + args + record(reads: r.bam, output_prefix: "${r.id}.md")
                }
        )
        marked_bam = marked
            .filter { r -> r.bam != null }
            .map { r -> record(id: r.id, bam: r.bam) }
        indexed = SAMTOOLS_INDEX(
            marked_bam.map { r -> r + args + record(input: r.bam) }
        )
        alignment = marked_bam.join(indexed, by: 'id')
        picard_metrics = marked.map { r -> record(id: r.id, picard_metrics: r.metrics) }
    }

    alignment.subscribe { r ->
        if (r.index == null) {
            error("FASTQ_ALIGN_DEDUP_BWAMEM3: no index was produced for id '${r.id}'.")
        }
    }

    // samtools stats, flagstat and idxstats on the final BAM
    stats = BAM_STATS_SAMTOOLS(
        alignment.map { r -> r + record(bai: r.index) },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<AlignDedup> = alignment
        .join(stats, by: 'id')
        .join(picard_metrics, by: 'id', remainder: true)
        .join(dupblaster_metrics, by: 'id', remainder: true)
        .filter { r -> r.bam != null }
}

record ReadsSample {
    id: String
    reads: List<Path>
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record AlignDedupArgs {
    bwamem3_mem_args: String?
    samtools_args: String?
    dupblaster_args: String?
    mako_args: String?
    picard_markduplicates_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record AlignDedup {
    id: String
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
    picard_metrics: Path?
    dupblaster_metrics: Path?
}
