// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { CELLRANGER_MKGTF } from '../../../modules/nf-core/cellranger/mkgtf/main'
include { CELLRANGER_MKREF } from '../../../modules/nf-core/cellranger/mkref/main'
include { CELLRANGER_COUNT } from '../../../modules/nf-core/cellranger/count/main'

workflow FASTQ_ALIGN_CELLRANGER {
    take:
    ch_reads  // channel: [ val(meta), path(reads) ]
    fasta     // value: [ val(meta), path(fasta) ] or [] with an existing reference
    gtf       // value: [ val(meta), path(gtf) ] or [] with an existing reference
    reference // value: [ val(meta), path(reference) ] or [] to build a reference

    main:
    if (!reference) {
        assert fasta && gtf : 'Provide a reference or both FASTA and GTF inputs.'
        CELLRANGER_MKGTF(gtf)
        // Reference preparation can supply the FASTA tuple on a channel.
        reference_name = fasta instanceof List ? fasta[0].id + '_reference' : fasta.map { meta, _fasta -> meta.id + '_reference' }.first()
        CELLRANGER_MKREF(fasta, CELLRANGER_MKGTF.out.gtf, reference_name)
        ch_reference = CELLRANGER_MKREF.out.reference.first()
    }
    else {
        ch_reference = reference
    }

    CELLRANGER_COUNT(ch_reads, ch_reference)

    ch_matrices_raw = CELLRANGER_COUNT.out.outs.map { meta, files ->
        tuple(meta + [input_type: 'raw'], (files instanceof List ? files : [files]).findAll { item -> item.parent.name == 'raw_feature_bc_matrix' })
    }
    ch_matrices_filtered = CELLRANGER_COUNT.out.outs.map { meta, files ->
        tuple(meta + [input_type: 'filtered'], (files instanceof List ? files : [files]).findAll { item -> item.parent.name == 'filtered_feature_bc_matrix' })
    }

    emit:
    outs              = CELLRANGER_COUNT.out.outs // channel: [ val(meta), path(outs) ]
    matrices_raw      = ch_matrices_raw           // channel: [ val(meta), path(matrices) ]
    matrices_filtered = ch_matrices_filtered      // channel: [ val(meta), path(matrices) ]
    reference         = ch_reference              // channel: [ val(meta), path(reference) ]
}
