// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

/*
 * Map reads, sort, index BAM file and run samtools stats, flagstat and idxstats
 */

nextflow.enable.types = true

include { CHROMAP_CHROMAP               } from '../../../modules/nf-core/chromap/chromap/main'
include { PICARD_ADDORREPLACEREADGROUPS } from '../../../modules/nf-core/picard/addorreplacereadgroups/main'
include { BAM_SORT_STATS_SAMTOOLS       } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_CHROMAP {
    take:
    ch_reads: Channel<ReadsSample>
    index: Value<Path>
    fasta_fai: Value<FastaFai>
    barcodes: Value<List<Path>?>
    whitelist: Value<Path?>
    chr_order: Value<Path?>
    pairs_chr_order: Value<Path?>
    update_readgroups: Boolean       // controls whether readgroups should be updated post alignment
    args: ChromapArgs

    main:
    mapped = CHROMAP_CHROMAP(
        ch_reads
            .combine(index: index)
            .combine(fasta: fasta_fai.map { ref -> ref.fasta })
            .combine(barcodes: barcodes)
            .combine(whitelist: whitelist)
            .combine(chr_order: chr_order)
            .combine(pairs_chr_order: pairs_chr_order)
            .map { r -> r + args }
    )

    ch_bam = mapped
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam) }

    // If needed update read groups
    if (update_readgroups) {
        ch_bam = PICARD_ADDORREPLACEREADGROUPS(
            ch_bam
                .combine(fasta_fai)
                .map { r, ref ->
                    r + ref + args + record(reads: r.bam, output_prefix: "${r.id}.rg")
                }
        ).filter { r -> r.bam != null }
    }

    sorted = BAM_SORT_STATS_SAMTOOLS(
        ch_bam.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.sorted") },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<ChromapAligned> = sorted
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

record BamSample {
    id: String
    bam: Path
}

record ChromapArgs {
    chromap_chromap_args: String?
    samtools_args: String?
    picard_addorreplacereadgroups_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record ChromapAligned {
    id: String
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
