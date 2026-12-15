// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GATK4_MERGEVCFS as MERGE_STRELKA_INDELS } from '../../../modules/nf-core/gatk4/mergevcfs/main'
include { GATK4_MERGEVCFS as MERGE_STRELKA_SNVS   } from '../../../modules/nf-core/gatk4/mergevcfs/main'
include { STRELKA_SOMATIC                         } from '../../../modules/nf-core/strelka/somatic/main'

workflow BAM_TUMOR_NORMAL_SOMATIC_VARIANT_CALLING_STRELKA {
    take:
    ch_cram: Channel<TumorNormalCram>
    dict: Path?
    fasta: Value<Reference>
    ch_intervals: Channel<IntervalScatter>
    args: StrelkaArgs

    main:
    // Combine cram and intervals for spread and gather strategy
    ch_cram_intervals = ch_cram
        .combine(ch_intervals)
        .map { r, iv ->
            def id = iv.intervals != null ? "${r.id}_${iv.intervals.name}" : r.id
            r + iv + record(id: id, sample_id: r.id)
        }

    ch_strelka = STRELKA_SOMATIC(
        ch_cram_intervals.combine(fasta).map { r, ref ->
            r + ref + args + record(
                input_normal: r.normal_cram,
                input_index_normal: r.normal_crai,
                input_tumor: r.tumor_cram,
                input_index_tumor: r.tumor_crai,
                manta_candidate_small_indels: r.manta_vcf,
                manta_candidate_small_indels_tbi: r.manta_tbi,
                target_bed: r.intervals,
                target_bed_index: r.intervals_index,
            )
        }
    )

    // Figuring out if there is one or more vcf(s) from the same sample
    ch_vcfs = ch_strelka.join(ch_cram_intervals, by: 'id')

    ch_no_intervals = ch_vcfs
        .filter { r -> r.num_intervals <= 1 }
        .map { r -> record(id: r.sample_id, vcf_indels: r.vcf_indels, vcf_snvs: r.vcf_snvs) }

    // Only when using intervals
    ch_to_merge = ch_vcfs
        .filter { r -> r.num_intervals > 1 }
        .map { r -> tuple(r.sample_id, r.num_intervals, record(vcf_indels: r.vcf_indels, vcf_snvs: r.vcf_snvs)) }
        .groupBy()
        .map { key, vcfs ->
            record(
                id: key,
                vcf_indels: vcfs.collect { v -> v.vcf_indels }.toSorted { f -> f.name },
                vcf_snvs: vcfs.collect { v -> v.vcf_snvs }.toSorted { f -> f.name },
            )
        }

    ch_merged_indels = MERGE_STRELKA_INDELS(
        ch_to_merge.map { r ->
            record(id: r.id, vcf: r.vcf_indels, dict: dict, gatk4_mergevcfs_args: args.merge_strelka_indels_args)
        }
    )
    ch_merged_snvs = MERGE_STRELKA_SNVS(
        ch_to_merge.map { r ->
            record(id: r.id, vcf: r.vcf_snvs, dict: dict, gatk4_mergevcfs_args: args.merge_strelka_snvs_args)
        }
    )

    ch_merged = ch_merged_indels
        .join(ch_merged_snvs.map { r -> record(id: r.id, vcf_snvs: r.vcf) }, by: 'id')
        .map { r -> record(id: r.id, vcf_indels: r.vcf, vcf_snvs: r.vcf_snvs) }

    emit:
    vcf: Channel<StrelkaVcfs> = ch_no_intervals
        .mix(ch_merged)
        .map { r -> r + record(variantcaller: 'strelka') }
}

record TumorNormalCram {
    id: String
    normal_cram: Path
    normal_crai: Path
    tumor_cram: Path
    tumor_crai: Path
    manta_vcf: Path?
    manta_tbi: Path?
}

record Reference {
    fasta: Path
    fai: Path
}

record IntervalScatter {
    intervals: Path?
    intervals_index: Path?
    num_intervals: Integer
}

record StrelkaArgs {
    strelka_somatic_args: String?
    merge_strelka_indels_args: String?
    merge_strelka_snvs_args: String?
}

record StrelkaVcfs {
    id: String
    variantcaller: String
    vcf_indels: Path
    vcf_snvs: Path
}
