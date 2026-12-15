// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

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
    ch_bam: Channel<RiboBam>
    fasta_gtf: Value<GenomeInput>
    args: RpbpArgs

    main:
    ch_genome = RPBP_PREPAREGENOME(
        fasta_gtf.map { g -> g + args }
    )

    ch_metagene = RPBP_EXTRACTMETAGENEPROFILES(
        ch_bam
            .combine(transcript_bed: ch_genome.map { g -> g.transcript_bed })
            .map { r -> r + args + record(output_prefix: "${r.id}.metagene") }
    )

    ch_metagene_bf = RPBP_ESTIMATEMETAGENEBAYESFACTORS(
        ch_metagene.map { r ->
            r + args + record(profile_csv: r.metagene, output_prefix: "${r.id}.metagene-bayes")
        }
    )

    ch_periodic = RPBP_SELECTPERIODICOFFSETS(
        ch_metagene_bf.map { r -> r + args + record(output_prefix: "${r.id}.offsets") }
    )

    ch_lengths_offsets = RPBP_GETPERIODICLENGTHSOFFSETS(
        ch_periodic.map { r ->
            r + args + record(
                periodic_offsets: r.periodic,
                output_prefix: "${r.id}.lengths-offsets",
            )
        }
    )

    ch_extract_in = ch_bam.join(ch_lengths_offsets, by: 'id')

    ch_profiles = RPBP_EXTRACTORFPROFILES(
        ch_extract_in
            .combine(orfs_genomic_bed: ch_genome.map { g -> g.orfs_genomic_bed })
            .combine(exons_bed: ch_genome.map { g -> g.orfs_exons_bed })
            .map { r -> r + args + record(output_prefix: "${r.id}.profiles") }
    )

    ch_orf_bayes = RPBP_ESTIMATEORFBAYESFACTORS(
        ch_profiles
            .combine(orfs_genomic_bed: ch_genome.map { g -> g.orfs_genomic_bed })
            .map { r -> r + args + record(output_prefix: "${r.id}.bayes-factors") }
    )

    ch_predicted = RPBP_SELECTFINALPREDICTIONSET(
        ch_orf_bayes
            .combine(fasta_gtf)
            .map { r, g ->
                r + args + record(genome_fasta: g.fasta, output_prefix: "${r.id}.predicted-orfs")
            }
    )

    ch_samples = ch_metagene
        .join(ch_metagene_bf.map { r -> record(id: r.id, metagene_bf: r.bayes_factors) }, by: 'id')
        .join(ch_periodic, by: 'id')
        .join(ch_lengths_offsets, by: 'id')
        .join(ch_profiles.map { r -> record(id: r.id, orf_profiles: r.profiles) }, by: 'id')
        .join(ch_orf_bayes.map { r -> record(id: r.id, orf_bayes: r.bayes_factors) }, by: 'id')
        .join(ch_predicted, by: 'id')

    emit:
    genome: Value<GenomeAnnotation> = ch_genome
    samples: Channel<RpbpSample> = ch_samples
}

record RiboBam {
    id: String
    bam: Path
    bai: Path
}

record GenomeInput {
    id: String
    fasta: Path
    gtf: Path
}

record RpbpArgs {
    rpbp_preparegenome_args: String?
    rpbp_extractmetageneprofiles_args: String?
    rpbp_estimatemetagenebayesfactors_args: String?
    rpbp_selectperiodicoffsets_args: String?
    rpbp_getperiodiclengthsoffsets_args: String?
    rpbp_extractorfprofiles_args: String?
    rpbp_estimateorfbayesfactors_args: String?
    rpbp_selectfinalpredictionset_args: String?
}

record GenomeAnnotation {
    id: String
    transcript_bed: Path
    orfs_genomic_bed: Path
    orfs_exons_bed: Path
    orfs_labels: Path
}

record RpbpSample {
    id: String
    metagene: Path
    metagene_bf: Path
    periodic: Path
    lengths_offsets: Path
    orf_profiles: Path
    orf_bayes: Path
    predicted: Path
    dna_fasta: Path
    protein_fasta: Path
}
