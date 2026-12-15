// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { HISAT2_ALIGN            } from '../../../modules/nf-core/hisat2/align/main'
include { BAM_SORT_STATS_SAMTOOLS } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_HISAT2 {
    take:
    reads: Channel<ReadsSample>
    index: Value<Path>
    splicesites: Value<Path?>
    fasta_fai: Value<FastaFai>
    save_unaligned: Boolean
    args: Hisat2Args

    main:
    aligned = HISAT2_ALIGN(
        reads
            .combine(index: index)
            .combine(splicesites: splicesites)
            .map { r -> r + args + record(save_unaligned: save_unaligned) }
    )

    sorted = BAM_SORT_STATS_SAMTOOLS(
        aligned.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.sorted") },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<Hisat2Aligned> = aligned
        .map { r -> record(id: r.id, orig_bam: r.bam, summary: r.summary, fastq: r.fastq) }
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

record Hisat2Args {
    hisat2_align_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record Hisat2Aligned {
    id: String
    orig_bam: Path
    summary: Path
    fastq: Set<Path>
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
