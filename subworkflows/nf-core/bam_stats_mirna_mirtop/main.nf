// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { MIRTOP_GFF    } from '../../../modules/nf-core/mirtop/gff/main'
include { MIRTOP_COUNTS } from '../../../modules/nf-core/mirtop/counts/main'
include { MIRTOP_EXPORT } from '../../../modules/nf-core/mirtop/export/main'
include { MIRTOP_STATS  } from '../../../modules/nf-core/mirtop/stats/main'

workflow BAM_STATS_MIRNA_MIRTOP {
    take:
    ch_bam: Channel<Bams>
    hairpin: Value<Path>
    gtf_species: Value<GtfSpecies>
    args: MirtopArgs

    main:

    ch_gff = MIRTOP_GFF(
        ch_bam
            .combine(hairpin: hairpin)
            .combine(gtf_species)
            .map { r, gs -> r + gs + args }
    )

    // Each process ignores the fields it doesn't declare
    ch_gff_input = ch_gff
        .combine(hairpin: hairpin)
        .combine(gtf_species)
        .map { r, gs -> r + gs + args + record(mirtop_gff: r.gff) }

    ch_counts = MIRTOP_COUNTS(ch_gff_input)
    ch_export = MIRTOP_EXPORT(ch_gff_input)
    ch_stats = MIRTOP_STATS(ch_gff_input)

    emit:
    samples: Channel<MirtopStats> = ch_gff
        .join(ch_export.map { r -> record(id: r.id, isomirs: r.tsv) }, by: 'id')
        .join(ch_counts.map { r -> record(id: r.id, counts: r.tsv) }, by: 'id')
        .join(ch_stats.map { r -> record(id: r.id, stats_txt: r.txt, stats_log: r.log) }, by: 'id')
}

record Bams {
    id: String
    bam: List<Path>
}

record GtfSpecies {
    gtf: Path
    species: String
}

record MirtopArgs {
    mirtop_gff_args: String?
    mirtop_counts_args: String?
    mirtop_export_args: String?
    mirtop_stats_args: String?
}

record MirtopStats {
    id: String
    gff: Path
    isomirs: Path?
    counts: Path
    stats_txt: Path
    stats_log: Path
}
