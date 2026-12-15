// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { METAPHLAN_MAKEDB               } from '../../../modules/nf-core/metaphlan/makedb/main'
include { METAPHLAN_METAPHLAN            } from '../../../modules/nf-core/metaphlan/metaphlan/main'
include { METAPHLAN_MERGEMETAPHLANTABLES } from '../../../modules/nf-core/metaphlan/mergemetaphlantables/main'

workflow FASTQ_TAXONOMIC_PROFILE_METAPHLAN {
    take:
    ch_fastq: Channel<Fastq>
    args: TaxonomicProfileArgs

    main:

    metaphlan_db = METAPHLAN_MAKEDB(record(id: 'metaphlan_db', metaphlan_makedb_args: args.metaphlan_makedb_args))

    ch_profiles = METAPHLAN_METAPHLAN(
        ch_fastq
            .combine(metaphlan_db)
            .map { r, db ->
                r + args + record(input: r.fastq, db_metaphlan_latest: db.db, save_samfile: false)
            }
    )

    metaphlan_merged_profiles_txt = METAPHLAN_MERGEMETAPHLANTABLES(
        ch_profiles
            .filter { r -> r.profile != null }
            .map { r -> tuple('all_samples', r.profile) }
            .groupBy()
            .map { key, profiles ->
                record(id: key, profiles: profiles.toSorted { p -> p.name }, metaphlan_mergemetaphlantables_args: args.metaphlan_mergemetaphlantables_args)
            }
    )

    emit:
    merged_taxa: Channel<MergedTaxa> = metaphlan_merged_profiles_txt
}

record Fastq {
    id: String
    single_end: Boolean
    fastq: List<Path>
}

record TaxonomicProfileArgs {
    metaphlan_makedb_args: String?
    metaphlan_metaphlan_args: String?
    metaphlan_mergemetaphlantables_args: String?
}

record MergedTaxa {
    id: String
    txt: Path
}
