// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SEQKIT_SANA } from '../../../modules/nf-core/seqkit/sana/main'
include { SEQKIT_PAIR } from '../../../modules/nf-core/seqkit/pair/main'

workflow FASTQ_SANITISE_SEQKIT {
    take:
    ch_reads: Channel<ReadsSample>
    args: SanitiseArgs

    main:
    // One item per file; paired-end samples give an R1 and an R2 item
    ch_items = ch_reads.flatMap { r ->
        if (r.single_end) {
            if (r.reads.size() != 1) {
                error("Error: Check your single_end value. Single-end reads should contain one file only.")
            }
            return [record(id: "${r.id}_single", sample_id: r.id, single_end: true, strandness: 'single', reads: r.reads[0])]
        }
        if (r.reads.size() != 2) {
            error("Error: Check your single_end value. Paired-end reads should contain two files; a forward and a reverse.")
        }
        return [
            record(id: "${r.id}_R1", sample_id: r.id, single_end: false, strandness: 'R1', reads: r.reads[0]),
            record(id: "${r.id}_R2", sample_id: r.id, single_end: false, strandness: 'R2', reads: r.reads[1]),
        ]
    }

    ch_sana = SEQKIT_SANA(
        ch_items.map { r -> r + args }
    )

    // Regroup the sanitised files per sample, R1 first
    ch_sanitised = ch_sana
        .join(ch_items.map { r -> record(id: r.id, sample_id: r.sample_id, single_end: r.single_end, strandness: r.strandness) }, by: 'id')
        .map { r -> tuple(r.sample_id, r.single_end ? 1 : 2, record(strandness: r.strandness, reads: r.reads)) }
        .groupBy()
        .map { key, items ->
            def sorted = items.toSorted { i -> i.strandness }
            record(id: key, single_end: sorted.size() == 1, reads: sorted.collect { i -> i.reads }.toList())
        }

    ch_single = ch_sanitised
        .filter { r -> r.single_end }
        .map { r -> record(id: r.id, single_end: true, reads: r.reads, unpaired_reads: []) }

    ch_pair = SEQKIT_PAIR(
        ch_sanitised.filter { r -> !r.single_end }.map { r -> r + args }
    )

    ch_paired = ch_pair.map { r ->
        record(id: r.id, single_end: false, reads: r.reads.toSorted { f -> f.name }, unpaired_reads: r.unpaired_reads.toSorted { f -> f.name })
    }

    emit:
    reads: Channel<SanitisedReads> = ch_single.mix(ch_paired)
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record SanitiseArgs {
    seqkit_sana_args: String?
    seqkit_pair_args: String?
}

record SanitisedReads {
    id: String
    single_end: Boolean
    reads: List<Path>
    unpaired_reads: List<Path>
}
