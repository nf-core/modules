// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Sort, index BAM file and run samtools stats, flagstat and idxstats
//

include { SAMTOOLS_SORT      } from '../../../modules/nf-core/samtools/sort/main'
include { BAM_STATS_SAMTOOLS } from '../bam_stats_samtools/main'

workflow BAM_SORT_STATS_SAMTOOLS {
    take:
    ch_bam // channel: [ val(meta), [ bam ] ]
    ch_fasta_fai // channel: [ val(meta), path(fasta), path(fai) ]
    index_format // string: index written alongside the sorted file, one of 'bai', 'csi' or 'crai'

    main:
    SAMTOOLS_SORT(ch_bam, ch_fasta_fai, index_format)

    // BAM by default; CRAM when ext.args contains '--output-fmt cram' (required for 'crai')
    ch_sorted = SAMTOOLS_SORT.out.bam.mix(SAMTOOLS_SORT.out.cram)

    ch_sorted
        .join(SAMTOOLS_SORT.out.index, by: [0])
        .set { ch_bam_bai }

    BAM_STATS_SAMTOOLS(ch_bam_bai, ch_fasta_fai)

    emit:
    bam      = ch_sorted // channel: [ val(meta), [ bam/cram ] ]
    index    = SAMTOOLS_SORT.out.index // channel: [ val(meta), [ index ] ]
    stats    = BAM_STATS_SAMTOOLS.out.stats // channel: [ val(meta), [ stats ] ]
    flagstat = BAM_STATS_SAMTOOLS.out.flagstat // channel: [ val(meta), [ flagstat ] ]
    idxstats = BAM_STATS_SAMTOOLS.out.idxstats // channel: [ val(meta), [ idxstats ] ]
}
