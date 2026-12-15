// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GFFCOMPARE          } from '../../../modules/nf-core/gffcompare/main'
include { GAWK as GAWK_FILTER } from '../../../modules/nf-core/gawk/main'
include { BEDTOOLS_INTERSECT  } from '../../../modules/nf-core/bedtools/intersect/main'
include { GAWK as GAWK_CONCAT } from '../../../modules/nf-core/gawk/main'

workflow GTF_HYBRIDMERGE_GFFCOMPARE {
    take:
    ch_novel_gtf: Channel<NovelGtf>
    reference_gtf: Value<Path>
    ch_backbone_gtf: Channel<BackboneGtf>
    class_codes: List<String>         // gffcompare class codes to keep, e.g. ['u'] or ['u', 'j', 'i']
    blacklist_bed: Value<Path?>        // null to skip the intersect
    args: HybridMergeArgs

    main:

    // Tag every novel transcript with a gffcompare class_code attribute.
    compared = GFFCOMPARE(
        ch_novel_gtf
            .combine(reference_gtf: reference_gtf)
            .map { r -> r + args + record(gtfs: [r.gtf]) }
    )

    // Drop transcripts whose class_code is not in the caller-supplied set.
    codes_csv = class_codes.join(',')
    filtered = GAWK_FILTER(
        compared.filter { r -> r.annotated_gtf != null }.map { r ->
            record(
                id: r.id,
                input: [r.annotated_gtf],
                suffix: "gtf",
                program_file: args.filter_awk,
                disable_redirect_output: false,
                gawk_args: "-v codes_csv='${codes_csv}'",
                output_prefix: "${r.id}_filtered",
            )
        }
    )

    // Send survivors through BEDTOOLS_INTERSECT only when a blacklist BED was supplied.
    // Bedtools args (-v for negation, -s for strand) are caller policy.
    after_filter = filtered.combine(blacklist_bed).map { r, bed -> record(id: r.id, gtf: r.output, bed: bed) }

    blacklisted = BEDTOOLS_INTERSECT(
        after_filter.filter { r -> r.bed != null }.map { r ->
            r + args + record(
                intervals1: r.gtf,
                intervals2: r.bed,
                suffix: '',
                output_prefix: "${r.id}_blacklisted",
            )
        }
    )

    post_blacklist = blacklisted
        .map { r -> record(id: r.id, gtf: r.intersect) }
        .mix(after_filter.filter { r -> r.bed == null })

    // Adopt the backbone's id (the hybrid identity follows the backbone) and stage
    // [backbone, novel] in that order so backbone gene rows reach the concat awk first.
    // Concatenate and synthesise missing gene rows with union spans.
    hybrid = GAWK_CONCAT(
        post_blacklist.combine(ch_backbone_gtf).map { novel, backbone ->
            record(
                id: backbone.id,
                input: [backbone.gtf, novel.gtf],
                suffix: "gtf",
                program_file: args.concat_awk,
                disable_redirect_output: false,
                output_prefix: "${backbone.id}_hybrid",
            )
        }
    )

    emit:
    hybrid: Channel<HybridGtf> = hybrid.map { r -> record(id: r.id, hybrid_gtf: r.output) }
    gffcompare: Channel<GffcompareOut> = compared.map { r ->
        record(id: r.id, stats: r.stats, tracking: r.tracking, loci: r.loci)
    }
}

record NovelGtf {
    id: String
    gtf: Path
}

record BackboneGtf {
    id: String
    gtf: Path
}

// filter_awk and concat_awk are the awk programs bundled with the upstream subworkflow (awk/filter.awk, awk/concat.awk)
record HybridMergeArgs {
    filter_awk: Path
    concat_awk: Path
    gffcompare_args: String?
    bedtools_intersect_args: String?
}

record HybridGtf {
    id: String
    hybrid_gtf: Path
}

record GffcompareOut {
    id: String
    stats: Path
    tracking: Path
    loci: Path
}
