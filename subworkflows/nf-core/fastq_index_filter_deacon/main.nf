// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { DEACON_INDEX  } from '../../../modules/nf-core/deacon/index/main'
include { DEACON_FILTER } from '../../../modules/nf-core/deacon/filter/main'

workflow FASTQ_INDEX_FILTER_DEACON {

    take:
    ch_fasta_reads // [ val(meta), [ fasta ], [ reads ] ]

    main:

    // Check if fastqs are single-end or paired-end
    ch_fasta_reads = ch_fasta_reads
        .map  { meta, fasta, reads ->
            if (meta.single_end) {
                if (reads instanceof List && reads.size() != 1) {
                    error("Error: Check your meta.single_end value. Single-end reads should contain one file only.")
                }
                return [ meta, fasta, reads ]
            } else {
                if (!(reads instanceof List) || reads.size() != 2) {
                    error("Error: Check your meta.single_end value. Paired-end reads should contain two files; a forward and a reverse.")
                }
                return [ meta, fasta, reads ]
            }
        }

    // Extract unique references; pre-built Deacon indexes (*.idx) are used as they are
    // This ensures each unique FASTA reference is indexed only once
    ch_unique_references = ch_fasta_reads
        .map { _meta, fasta, _reads -> fasta }
        .unique()
        .branch { reference ->
            index: reference.name.endsWith('.idx')
            fasta: true
        }

    // Index unique FASTA files only
    DEACON_INDEX ( ch_unique_references.fasta.map { fasta -> [ [ id: fasta.baseName ], fasta ] } )

    // Match indexes back to original samples using reference file base name
    ch_indexes = DEACON_INDEX.out.index
        .map { meta_fasta, index -> [ meta_fasta.id, index ] }
        .mix( ch_unique_references.index.map { index -> [ index.baseName, index ] } )

    ch_reads_with_index = ch_fasta_reads
        .map { meta, fasta, reads ->
            [ fasta.baseName, meta, reads ]
        }
        .combine(ch_indexes, by: 0)
        .map { _fasta_id, meta, reads, index ->
            [ meta, index, reads ]
        }

    // Filter reads using the matched index
    DEACON_FILTER(ch_reads_with_index)

    // Create output channel with indexes, the original sample-level metadata and index id
    ch_index_with_meta = ch_reads_with_index
        .map { meta, index, _reads -> [ meta + [ index_id: index.baseName ], index ] }


    emit:
    index          = ch_index_with_meta               // channel: [ val(meta), [ index ] ]
    fastq_filtered = DEACON_FILTER.out.fastq_filtered // channel: [ val(meta), [ fastq ] ]
    summary        = DEACON_FILTER.out.log            // channel: [ val(meta), [ log ] ]
}
