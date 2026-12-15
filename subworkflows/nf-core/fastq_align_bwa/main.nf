// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Alignment with BWA

nextflow.enable.types = true

include { BWA_MEM                 } from '../../../modules/nf-core/bwa/mem/main'
include { BAM_SORT_STATS_SAMTOOLS } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_BWA {
    take:
    ch_reads: Channel<ReadsSample>
    index: Value<Path>
    sort_bam: Boolean
    fasta_fai: Value<FastaFai>
    args: BwaArgs

    main:
    aligned = BWA_MEM(
        ch_reads
            .combine(index: index)
            .combine(fasta: fasta_fai.map { ref -> ref.fasta })
            .map { r -> r + args + record(sort_bam: sort_bam) }
    )

    bam_orig = aligned.filter { r -> r.bam != null }

    sorted = BAM_SORT_STATS_SAMTOOLS(
        bam_orig.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.sorted") },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<BwaAligned> = bam_orig
        .map { r -> record(id: r.id, bam_orig: r.bam) }
        .join(sorted, by: 'id')
}

record ReadsSample {
    id: String
    reads: List<Path>
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record BwaArgs {
    bwa_mem_args: String?
    samtools_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record BwaAligned {
    id: String
    bam_orig: Path
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
