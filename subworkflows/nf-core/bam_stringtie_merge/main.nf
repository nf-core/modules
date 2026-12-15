// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { STRINGTIE_STRINGTIE } from '../../../modules/nf-core/stringtie/stringtie/main'
include { STRINGTIE_MERGE     } from '../../../modules/nf-core/stringtie/merge/main'

workflow BAM_STRINGTIE_MERGE {
    take:
    ch_bams: Channel<Bams>
    mode: List<String>?
    chrgtf: Value<Path>
    args: StringtieMergeArgs

    main:

    ch_transcripts = STRINGTIE_STRINGTIE(
        ch_bams.combine(annotation_gtf: chrgtf).map { r -> r + args + record(mode: mode) }
    )

    collected_gtfs = ch_transcripts
        .map { r -> tuple('stringtie_merge', r.transcript_gtf) }
        .groupBy()
        .map { key, gtfs -> record(id: key, gtf: gtfs.toSorted { gtf -> gtf.name }) }

    ch_merged = STRINGTIE_MERGE(
        collected_gtfs.combine(chrgtf).map { r, gtf ->
            record(id: r.id, gtf: r.gtf, annotation_gtf: gtf, stringtie_merge_args: args.stringtie_merge_args)
        }
    )

    emit:
    stringtie_gtf: Channel<MergedGtf> = ch_merged
}

record Bams {
    id: String
    srbam: List<Path>?
    lrbam: List<Path>?
}

record StringtieMergeArgs {
    stringtie_stringtie_args: String?
    stringtie_stringtie_args2: String?
    stringtie_merge_args: String?
}

record MergedGtf {
    id: String
    merged_gtf: Path
}
