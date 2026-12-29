// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { SVDSS_INDEX  } from '../../../modules/nf-core/svdss/index/main'
include { SVDSS_SMOOTH } from '../../../modules/nf-core/svdss/smooth/main'
include { SVDSS_SEARCH } from '../../../modules/nf-core/svdss/search/main'
include { SVDSS_CALL   } from '../../../modules/nf-core/svdss/call/main'

workflow BAM_VARIANT_CALLING_SVDSS {

    take:
    ch_bam          // channel: [ val(meta), path(bam), path(bai) ]
    ch_reference    // channel: [ val(meta2), path(fasta), path(index) ]; index built from fasta when []
    val_skip_smooth // boolean: skip SVDSS smooth and call from the input BAM

    main:

    ch_fasta_value = ch_reference
        .map { meta, fasta, _index -> [ meta, fasta ] }
        .first()

    ch_reference_split = ch_reference.branch { _meta, _fasta, index ->
        prebuilt: index
        build: true
    }

    SVDSS_INDEX(
        ch_reference_split.build.map { meta, fasta, _index -> [ meta, fasta ] },
        'fmd'
    )
    ch_index_value = ch_reference_split.prebuilt
        .map { meta, _fasta, index -> [ meta, index ] }
        .mix(SVDSS_INDEX.out.index)
        .first()

    ch_smoothed_bam = channel.empty()
    ch_smoothed_bai = channel.empty()
    if (val_skip_smooth) {
        ch_bam_bai = ch_bam
    } else {
        SVDSS_SMOOTH(ch_bam, ch_fasta_value)
        ch_smoothed_bam = SVDSS_SMOOTH.out.bam
        ch_smoothed_bai = SVDSS_SMOOTH.out.bai
        ch_bam_bai = ch_smoothed_bam.join(ch_smoothed_bai, failOnMismatch: true, failOnDuplicate: true)
    }

    SVDSS_SEARCH(
        ch_bam_bai.map { meta, bam, _bai -> [ meta, bam ] },
        ch_index_value
    )

    SVDSS_CALL(
        ch_bam_bai.join(SVDSS_SEARCH.out.sfs, failOnMismatch: true, failOnDuplicate: true),
        ch_fasta_value
    )

    emit:
    vcf          = SVDSS_CALL.out.vcf   // channel: [ val(meta), path(vcf) ]
    sfs          = SVDSS_SEARCH.out.sfs // channel: [ val(meta), path(sfs) ]
    smoothed_bam = ch_smoothed_bam      // channel: [ val(meta), path(bam) ]
    smoothed_bai = ch_smoothed_bai      // channel: [ val(meta), path(bai) ]
    index        = ch_index_value       // channel: [ val(meta2), path(index) ]
}
