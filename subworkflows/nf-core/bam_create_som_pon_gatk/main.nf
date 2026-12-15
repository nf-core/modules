// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run GATK mutect2, genomicsdbimport and createsomaticpanelofnormals

nextflow.enable.types = true

include { GATK4_CREATESOMATICPANELOFNORMALS } from '../../../modules/nf-core/gatk4/createsomaticpanelofnormals/main'
include { GATK4_GENOMICSDBIMPORT            } from '../../../modules/nf-core/gatk4/genomicsdbimport/main'
include { GATK4_MERGEMUTECTSTATS            } from '../../../modules/nf-core/gatk4/mergemutectstats/main'
include { GATK4_MERGEVCFS                   } from '../../../modules/nf-core/gatk4/mergevcfs/main'
include { GATK4_MUTECT2                     } from '../../../modules/nf-core/gatk4/mutect2/main'

workflow BAM_CREATE_SOM_PON_GATK {
    take:
    input: Channel<BamSample>
    references: Value<Reference>
    pon_name: String
    intervals_gendb: Value<Path>
    intervals_num: Channel<IntervalScatter>
    args: SomPonArgs

    main:
    // Combine input and intervals for scatter and gather strategy
    input_intervals = input
        .combine(intervals_num)
        .map { r, iv ->
            def id = iv.num_intervals > 1 ? "${r.id}_${iv.intervals.name}" : r.id
            r + iv + record(id: id, sample_id: r.id)
        }

    // Perform variant calling for each sample using mutect2 module in panel of normals mode
    mutect2 = GATK4_MUTECT2(
        input_intervals
            .combine(references)
            .map { r, ref ->
                r + ref + args + record(input: [r.input], input_index: [r.input_index])
            }
    )

    called = mutect2.join(input_intervals, by: 'id')

    // Only when using intervals: group outputs by sample and merge
    by_sample = called
        .filter { r -> r.num_intervals > 1 }
        .map { r -> tuple(r.sample_id, r.num_intervals, record(vcf: r.vcf, stats: r.stats)) }
        .groupBy()
        .map { key, files ->
            def sorted = files.toSorted { f -> f.vcf.name }
            record(id: key, vcfs: sorted.collect { f -> f.vcf }, stats: sorted.collect { f -> f.stats })
        }

    merged_stats = GATK4_MERGEMUTECTSTATS(
        by_sample.map { r -> r + args + record(stats: r.stats.toList()) }
    )
    merged_vcf = GATK4_MERGEVCFS(
        by_sample
            .combine(references)
            .map { r, ref -> r + ref + args + record(vcf: r.vcfs.toList()) }
    )

    // Mix merged and non-interval outputs
    mutect2_samples = called
        .filter { r -> r.num_intervals <= 1 }
        .map { r -> record(id: r.sample_id, vcf: r.vcf, tbi: r.tbi, stats: r.stats) }
        .mix(
            merged_vcf.join(merged_stats, by: 'id')
        )

    // All sample vcfs and indexes sorted by id; nothing is emitted when there are no samples
    cohort = mutect2_samples
        .collect()
        .flatMap { items ->
            items.isEmpty() ? [] : [items.toSorted { r -> r.id }]
        }
        .map { items ->
            record(vcf: items.collect { r -> r.vcf }, tbi: items.collect { r -> r.tbi })
        }

    // Convert all sample vcfs into a genomicsdb workspace using genomicsdbimport
    genomicsdb = GATK4_GENOMICSDBIMPORT(
        cohort.combine(interval_file: intervals_gendb).map { c ->
            c + args + record(
                id: pon_name,
                run_intlist: false,
                run_updatewspace: false,
                input_map: false,
            )
        }
    )

    // Create PON from the genomicsdb workspace using createsomaticpanelofnormals
    pon = GATK4_CREATESOMATICPANELOFNORMALS(
        genomicsdb.combine(references).map { r, ref -> r + ref + args }
    )

    emit:
    genomicsdb: Channel<Genomicsdb> = genomicsdb
    mutect2: Channel<Mutect2Sample> = mutect2_samples
    pon: Channel<Pon> = pon
}

record BamSample {
    id: String
    input: Path
    input_index: Path
}

record Reference {
    fasta: Path
    fai: Path
    gzi: Path?
    dict: Path
}

record IntervalScatter {
    intervals: Path?
    num_intervals: Integer
}

record SomPonArgs {
    gatk4_mutect2_args: String?
    gatk4_mergemutectstats_args: String?
    gatk4_mergevcfs_args: String?
    gatk4_genomicsdbimport_args: String?
    gatk4_createsomaticpanelofnormals_args: String?
}

record Genomicsdb {
    id: String
    genomicsdb: Path?
}

record Mutect2Sample {
    id: String
    vcf: Path
    tbi: Path
    stats: Path
}

record Pon {
    id: String
    vcf: Path
    tbi: Path
}
