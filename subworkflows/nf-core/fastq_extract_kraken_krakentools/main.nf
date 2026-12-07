// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { KRAKEN2_KRAKEN2                } from '../../../modules/nf-core/kraken2/kraken2/main'
include { KRAKENTOOLS_EXTRACTKRAKENREADS } from '../../../modules/nf-core/krakentools/extractkrakenreads/main'

workflow FASTQ_EXTRACT_KRAKEN_KRAKENTOOLS {

    take:
    ch_reads  // channel: [ val(meta), path(reads) ]
    ch_db     // channel: [ val(meta2), path(db) ]
    val_taxid // string: taxonomic ids, separated by spaces

    main:

    KRAKEN2_KRAKEN2 ( ch_reads, ch_db, true, true )

    ch_extract_input = KRAKEN2_KRAKEN2.out.classified_reads_assignment
        .join(KRAKEN2_KRAKEN2.out.classified_reads_fastq, failOnMismatch: true)
        .join(KRAKEN2_KRAKEN2.out.report, failOnMismatch: true)

    KRAKENTOOLS_EXTRACTKRAKENREADS ( val_taxid, ch_extract_input )

    emit:
    kraken2_report          = KRAKEN2_KRAKEN2.out.report                                 // channel: [ val(meta), path ]
    extracted_kraken2_reads = KRAKENTOOLS_EXTRACTKRAKENREADS.out.extracted_kraken2_reads // channel: [ val(meta), [ fastq.gz/fasta.gz ] ]
    multiqc_files           = KRAKEN2_KRAKEN2.out.report.map{ _meta, report -> report }  // channel: [ path ]
}
