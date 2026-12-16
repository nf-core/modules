// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Alignment with BWA to an additional genome, then use BAMCMP to remove reads that map to the second genome.
//

include { BWA_MEM as BWA_MEM_PRIMARY                                    } from '../../../modules/nf-core/bwa/mem/main'
include { BWA_MEM as BWA_MEM_CONTAMINANT                                } from '../../../modules/nf-core/bwa/mem/main'
include { BAMCMP                                                        } from '../../../modules/nf-core/bamcmp/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_UNFILTERED } from '../bam_sort_stats_samtools/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_FILTERED   } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_BAMCMP_BWA {
    take:
    ch_reads // channel (mandatory): [ val(meta), [ path(reads) ] ]
    ch_primary_index // channel (mandatory): [ val(meta2), path(index) ]
    ch_contaminant_index // channel (mandatory): [ val(meta3), path(ch_contaminant_index) ]
    ch_fasta_fai // channel (optional) : [ val(meta4), path(fasta), path(fai) ]
    index_format // string: index written alongside the sorted file, one of 'bai', 'csi' or 'crai'

    main:

    //
    // Map reads with BWA to the primary index, must be queryname sorted (controlled by config)
    //

    ch_fasta = ch_fasta_fai.map { it -> tuple(it[0], it[1]) }

    BWA_MEM_PRIMARY(ch_reads, ch_primary_index, ch_fasta, true)

    //
    // Map reads with BWA to the contaminant index, must be queryname sorted (controlled by config)
    //

    BWA_MEM_CONTAMINANT(ch_reads, ch_contaminant_index, [[], []], true)

    //
    // Use BAMCMP to retain only reads which map better to the primary genome.
    // It is highly recommended to use the "as" method, not the default "mapq" method as is included in the config.
    // This is because reads that align perfectly to multiple places in the contamination genome are given a MAPQ of 0,
    // so they would be retained if they map badly to the primary genome, but with MAPQ > 0.
    //

    ch_both_bams = BWA_MEM_PRIMARY.out.bam.join(BWA_MEM_CONTAMINANT.out.bam, by: [0], failOnDuplicate: true, failOnMismatch: true)

    BAMCMP(ch_both_bams)
    //
    // Sort, index primary unfiltered BAM file and run samtools stats, flagstat and idxstats
    //

    BAM_SORT_STATS_SAMTOOLS_UNFILTERED(BWA_MEM_PRIMARY.out.bam, ch_fasta_fai, index_format)

    //
    // Sort, index filtered BAM file and run samtools stats, flagstat and idxstats
    //

    BAM_SORT_STATS_SAMTOOLS_FILTERED(BAMCMP.out.primary_filtered_bam, ch_fasta_fai, index_format)

    emit:
    bam                 = BAM_SORT_STATS_SAMTOOLS_FILTERED.out.reads // channel: [ val(meta), path(bam) ]
    index               = BAM_SORT_STATS_SAMTOOLS_FILTERED.out.index // channel: [ val(meta), path(index) ]
    stats               = BAM_SORT_STATS_SAMTOOLS_FILTERED.out.stats // channel: [ val(meta), path(stats) ]
    flagstat            = BAM_SORT_STATS_SAMTOOLS_FILTERED.out.flagstat // channel: [ val(meta), path(flagstat) ]
    idxstats            = BAM_SORT_STATS_SAMTOOLS_FILTERED.out.idxstats // channel: [ val(meta), path(idxstats) ]
    contaminant_bam     = BAMCMP.out.contamination_bam // channel: [ val(meta), path(bam) ]
    unfiltered_bam      = BAM_SORT_STATS_SAMTOOLS_UNFILTERED.out.reads // channel: [ val(meta), path(bam) ]
    unfiltered_index    = BAM_SORT_STATS_SAMTOOLS_UNFILTERED.out.index // channel: [ val(meta), path(index) ]
    unfiltered_stats    = BAM_SORT_STATS_SAMTOOLS_UNFILTERED.out.stats // channel: [ val(meta), path(stats) ]
    unfiltered_flagstat = BAM_SORT_STATS_SAMTOOLS_UNFILTERED.out.flagstat // channel: [ val(meta), path(flagstat) ]
    unfiltered_idxstats = BAM_SORT_STATS_SAMTOOLS_UNFILTERED.out.idxstats // channel: [ val(meta), path(idxstats) ]
}
