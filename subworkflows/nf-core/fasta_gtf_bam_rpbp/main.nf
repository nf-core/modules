// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { RPBP_PREPAREGENOME                } from '../../../modules/nf-core/rpbp/preparegenome/main'
include { RPBP_EXTRACTMETAGENEPROFILES      } from '../../../modules/nf-core/rpbp/extractmetageneprofiles/main'
include { RPBP_ESTIMATEMETAGENEBAYESFACTORS } from '../../../modules/nf-core/rpbp/estimatemetagenebayesfactors/main'
include { RPBP_SELECTPERIODICOFFSETS        } from '../../../modules/nf-core/rpbp/selectperiodicoffsets/main'
include { RPBP_GETPERIODICLENGTHSOFFSETS    } from '../../../modules/nf-core/rpbp/getperiodiclengthsoffsets/main'
include { RPBP_EXTRACTORFPROFILES           } from '../../../modules/nf-core/rpbp/extractorfprofiles/main'
include { RPBP_ESTIMATEORFBAYESFACTORS      } from '../../../modules/nf-core/rpbp/estimateorfbayesfactors/main'
include { RPBP_SELECTFINALPREDICTIONSET     } from '../../../modules/nf-core/rpbp/selectfinalpredictionset/main'

workflow FASTA_GTF_BAM_RPBP {

    take:
    ch_bam        // channel: [ val(meta), path(bam), path(bai) ] - Ribo-seq BAMs
    ch_fasta_gtf  // channel (single value): [ val(meta), path(fasta), path(gtf) ]

    main:

    RPBP_PREPAREGENOME(ch_fasta_gtf)

    ch_transcript_bed   = RPBP_PREPAREGENOME.out.transcript_bed.first()
    ch_orfs_genomic_bed = RPBP_PREPAREGENOME.out.orfs_genomic_bed.first()
    ch_orfs_exons_bed   = RPBP_PREPAREGENOME.out.orfs_exons_bed.first()
    ch_genome_fasta     = ch_fasta_gtf.map { meta, fasta, _gtf -> [ meta, fasta ] }.first()

    RPBP_EXTRACTMETAGENEPROFILES (
        ch_bam,
        ch_transcript_bed
    )

    RPBP_ESTIMATEMETAGENEBAYESFACTORS (
        RPBP_EXTRACTMETAGENEPROFILES.out.metagene
    )

    RPBP_SELECTPERIODICOFFSETS (
        RPBP_ESTIMATEMETAGENEBAYESFACTORS.out.bayes_factors
    )

    RPBP_GETPERIODICLENGTHSOFFSETS (
        RPBP_SELECTPERIODICOFFSETS.out.periodic
    )

    ch_extract_in = ch_bam
        .join(RPBP_GETPERIODICLENGTHSOFFSETS.out.lengths_offsets, by: 0)

    RPBP_EXTRACTORFPROFILES (
        ch_extract_in,
        ch_orfs_genomic_bed,
        ch_orfs_exons_bed
    )

    RPBP_ESTIMATEORFBAYESFACTORS (
        RPBP_EXTRACTORFPROFILES.out.profiles,
        ch_orfs_genomic_bed
    )

    RPBP_SELECTFINALPREDICTIONSET (
        RPBP_ESTIMATEORFBAYESFACTORS.out.bayes_factors,
        ch_genome_fasta
    )

    emit:
    transcript_bed   = RPBP_PREPAREGENOME.out.transcript_bed               // channel: [ val(meta), path(*.annotated.bed.gz) ]
    orfs_genomic_bed = RPBP_PREPAREGENOME.out.orfs_genomic_bed             // channel: [ val(meta), path(*.orfs-genomic.annotated.bed.gz) ]
    orfs_exons_bed   = RPBP_PREPAREGENOME.out.orfs_exons_bed               // channel: [ val(meta), path(*.orfs-exons.annotated.bed.gz) ]
    orfs_labels      = RPBP_PREPAREGENOME.out.orfs_labels                  // channel: [ val(meta), path(*.orfs-labels.annotated.tab.gz) ]
    metagene         = RPBP_EXTRACTMETAGENEPROFILES.out.metagene           // channel: [ val(meta), path(*.metagene.csv.gz) ]
    metagene_bf      = RPBP_ESTIMATEMETAGENEBAYESFACTORS.out.bayes_factors // channel: [ val(meta), path(*.metagene-bayes.csv.gz) ]
    periodic         = RPBP_SELECTPERIODICOFFSETS.out.periodic             // channel: [ val(meta), path(*.offsets.csv.gz) ]
    lengths_offsets  = RPBP_GETPERIODICLENGTHSOFFSETS.out.lengths_offsets  // channel: [ val(meta), path(*.lengths-offsets.tsv) ]
    orf_profiles     = RPBP_EXTRACTORFPROFILES.out.profiles                // channel: [ val(meta), path(*.profiles.mtx.gz) ]
    orf_bayes        = RPBP_ESTIMATEORFBAYESFACTORS.out.bayes_factors      // channel: [ val(meta), path(*.bayes-factors.bed.gz) ]
    predicted        = RPBP_SELECTFINALPREDICTIONSET.out.predicted         // channel: [ val(meta), path(*.predicted-orfs.bed.gz) ]
    dna_fasta        = RPBP_SELECTFINALPREDICTIONSET.out.dna_fasta         // channel: [ val(meta), path(*.predicted-orfs.dna.fa) ]
    protein_fasta    = RPBP_SELECTFINALPREDICTIONSET.out.protein_fasta     // channel: [ val(meta), path(*.predicted-orfs.protein.fa) ]
}
