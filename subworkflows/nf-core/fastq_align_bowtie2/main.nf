// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Alignment with Bowtie2

nextflow.enable.types = true

include { BOWTIE2_ALIGN           } from '../../../modules/nf-core/bowtie2/align/main'
include { BAM_SORT_STATS_SAMTOOLS } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_BOWTIE2 {
    take:
    ch_reads: Channel<ReadsSample>
    index: Value<Path>
    save_unaligned: Boolean
    sort_bam: Boolean
    fasta_fai: Value<FastaFai>
    args: Bowtie2Args

    main:
    aligned = BOWTIE2_ALIGN(
        ch_reads
            .combine(index: index)
            .combine(fasta: fasta_fai.map { ref -> ref.fasta })
            .map { r -> r + args + record(save_unaligned: save_unaligned, sort_bam: sort_bam) }
    )

    bam_orig = aligned.filter { r -> r.bam != null }

    sorted = BAM_SORT_STATS_SAMTOOLS(
        bam_orig.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.sorted") },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<Bowtie2Aligned> = bam_orig
        .map { r -> record(id: r.id, bam_orig: r.bam, log_out: r.log, fastq: r.fastq) }
        .join(sorted, by: 'id')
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

record Bowtie2Args {
    bowtie2_align_args: String?
    samtools_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record Bowtie2Aligned {
    id: String
    bam_orig: Path
    log_out: Path
    fastq: Set<Path>
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
