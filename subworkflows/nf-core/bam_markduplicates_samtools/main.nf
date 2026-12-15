// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Mark duplicates with samtools: collate, fixmate, sort, markdup

nextflow.enable.types = true

include { SAMTOOLS_COLLATE } from '../../../modules/nf-core/samtools/collate/main'
include { SAMTOOLS_FIXMATE } from '../../../modules/nf-core/samtools/fixmate/main'
include { SAMTOOLS_SORT    } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_MARKDUP } from '../../../modules/nf-core/samtools/markdup/main'

workflow BAM_MARKDUPLICATES_SAMTOOLS {
    take:
    ch_bam: Channel<BamIn>
    fasta_fai: Value<FastaFai>
    args: MarkduplicatesArgs

    main:
    collated = SAMTOOLS_COLLATE(
        ch_bam
            .combine(fasta_fai)
            .map { r, ref ->
                r + ref + args + record(input: r.bam, output_prefix: "${r.id}.collate")
            }
    )

    // Explicit output prefixes keep each step's output from colliding with its input name
    fixmated = SAMTOOLS_FIXMATE(
        collated
            .filter { r -> r.bam != null }
            .combine(fasta_fai)
            .map { r, ref ->
                r + ref + args + record(input: r.bam, output_prefix: "${r.id}.fixmate")
            }
    )

    sorted = SAMTOOLS_SORT(
        fixmated
            .filter { r -> r.bam != null }
            .combine(fasta_fai)
            .map { r, ref -> r + ref + args + record(bam: [r.bam], output_prefix: "${r.id}.sort") }
    )

    marked = SAMTOOLS_MARKDUP(
        sorted
            .filter { r -> r.bam != null }
            .combine(fasta_fai)
            .map { r, ref ->
                r + ref + args + record(input: r.bam, output_prefix: "${r.id}.markdup")
            }
    )

    emit:
    bam: Channel<MarkdupBam> = marked.filter { r -> r.bam != null }
}

record BamIn {
    id: String
    bam: Path
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record MarkduplicatesArgs {
    samtools_collate_args: String?
    samtools_fixmate_args: String?
    samtools_sort_args: String?
    samtools_markdup_args: String?
}

record MarkdupBam {
    id: String
    bam: Path
}
