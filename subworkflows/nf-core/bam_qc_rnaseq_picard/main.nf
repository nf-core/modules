// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Collect RNA-seq, duplication and insert size metrics from BAM files with Picard
//

include { GATK4_MARKDUPLICATES            } from '../../../modules/nf-core/gatk4/markduplicates/main'
include { PICARD_COLLECTINSERTSIZEMETRICS } from '../../../modules/nf-core/picard/collectinsertsizemetrics/main'
include { PICARD_COLLECTRNASEQMETRICS     } from '../../../modules/nf-core/picard/collectrnaseqmetrics/main'

workflow BAM_QC_RNASEQ_PICARD {
    take:
    ch_bam            // channel: [ val(meta), path(bam) ]
    ch_fasta_fai      // channel: [ val(meta), path(fasta), path(fai) ]
    ch_refflat        // channel: [ val(meta), path(refflat) ]
    ch_rrna_intervals // channel: [ val(meta), path(interval_list) ], the interval list may be empty ([])

    main:
    ch_fasta = ch_fasta_fai.map { _meta, fasta, _fai -> fasta }

    PICARD_COLLECTRNASEQMETRICS(
        ch_bam,
        ch_refflat.map { _meta, refflat -> refflat },
        ch_fasta,
        ch_rrna_intervals.map { _meta, interval_list -> interval_list },
    )

    GATK4_MARKDUPLICATES(
        ch_bam,
        ch_fasta,
        ch_fasta_fai.map { _meta, _fasta, fai -> fai },
    )

    PICARD_COLLECTINSERTSIZEMETRICS(ch_bam)

    emit:
    rnaseq_metrics       = PICARD_COLLECTRNASEQMETRICS.out.metrics       // channel: [ val(meta), path(rna_metrics) ]
    rnaseq_pdf           = PICARD_COLLECTRNASEQMETRICS.out.pdf           // channel: [ val(meta), path(pdf) ]
    bam                  = GATK4_MARKDUPLICATES.out.bam                  // channel: [ val(meta), path(bam) ]
    bai                  = GATK4_MARKDUPLICATES.out.bai                  // channel: [ val(meta), path(bai) ]
    cram                 = GATK4_MARKDUPLICATES.out.cram                 // channel: [ val(meta), path(cram) ]
    crai                 = GATK4_MARKDUPLICATES.out.crai                 // channel: [ val(meta), path(crai) ]
    duplicate_metrics    = GATK4_MARKDUPLICATES.out.metrics              // channel: [ val(meta), path(metrics) ]
    insertsize_metrics   = PICARD_COLLECTINSERTSIZEMETRICS.out.metrics   // channel: [ val(meta), path(txt) ]
    insertsize_histogram = PICARD_COLLECTINSERTSIZEMETRICS.out.histogram // channel: [ val(meta), path(pdf) ]
}
