// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// FASTQ_CONTAM_SEQTK_KRAKEN: Subsample FASTQs and perform contamination screening
//
include { KRAKEN2_KRAKEN2 as KRAKEN2 } from '../../../modules/nf-core/kraken2/kraken2/main'
include { SEQTK_SAMPLE               } from '../../../modules/nf-core/seqtk/sample/main'

workflow FASTQ_CONTAM_SEQTK_KRAKEN {

    take:
        ch_reads    //channel: [mandatory] meta,reads
        sample_size //channel: [mandatory] val(sample_size), number of reads (or fraction) to subsample
        kraken2_db  //channel: [mandatory] meta2,db (Kraken2 DB to use for screening)

    main:
        // n_reads goes into meta so that several sample sizes do not collide on file names
        ch_reads
            .combine(sample_size)
            .map { meta, reads, n_reads ->
                [ meta + [n_reads: n_reads], reads, n_reads ]
            }
            .set { ch_reads_with_n }

        SEQTK_SAMPLE(ch_reads_with_n)

        KRAKEN2(SEQTK_SAMPLE.out.reads,
                kraken2_db,
                false,
                false
        )

    emit:
        reports  = KRAKEN2.out.report      // channel: [ [meta], report ]
        reads    = SEQTK_SAMPLE.out.reads // channel: [ [meta], reads  ]
}
