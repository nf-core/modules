// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FASTQ_SANITISE_SEQKIT } from '../fastq_sanitise_seqkit/main'
include { SEQKIT_SEQ            } from '../../../modules/nf-core/seqkit/seq/main'
include { SEQKIT_REPLACE        } from '../../../modules/nf-core/seqkit/replace/main'
include { SEQKIT_RMDUP          } from '../../../modules/nf-core/seqkit/rmdup/main'

workflow FASTQ_PREPROCESS_SEQKIT {
    take:
    ch_reads: Channel<ReadsSample>
    skip_seqkit_sana_pair: Boolean
    skip_seqkit_seq: Boolean
    skip_seqkit_replace: Boolean
    skip_seqkit_rmdup: Boolean
    args: PreprocessArgs

    main:
    ch_input = ch_reads

    if (!skip_seqkit_sana_pair) {
        ch_input = FASTQ_SANITISE_SEQKIT(ch_reads, args)
    }

    // One item per file; paired-end samples give an R1 and an R2 item. The sample id is unique, so it keeps items apart when regrouping.
    ch_items = ch_input.flatMap { r ->
        if (r.single_end) {
            if (r.reads.size() != 1) {
                error("Error: Check your single_end value. Single-end reads should contain one file only.")
            }
            return [record(id: "${r.id}_single", sample_id: r.id, single_end: true, strandness: 'single', fastx: r.reads[0])]
        }
        if (r.reads.size() != 2) {
            error("Error: Check your single_end value. Paired-end data should have exactly 2 files.")
        }
        return [
            record(id: "${r.id}_R1", sample_id: r.id, single_end: false, strandness: 'R1', fastx: r.reads[0]),
            record(id: "${r.id}_R2", sample_id: r.id, single_end: false, strandness: 'R2', fastx: r.reads[1]),
        ]
    }

    ch_reads_split = ch_items.map { r -> record(id: r.id, fastx: r.fastx) }

    if (!skip_seqkit_seq) {
        ch_reads_split = SEQKIT_SEQ(
            ch_reads_split
                .join(ch_items.map { r -> record(id: r.id, strandness: r.strandness) }, by: 'id')
                .map { r ->
                    r + args + record(output_prefix: "intermediate_seqkit_seq_${r.strandness}")
                }
        )
    }

    if (!skip_seqkit_replace) {
        ch_reads_split = SEQKIT_REPLACE(
            ch_reads_split.join(ch_items.map { r -> record(id: r.id, strandness: r.strandness) }, by: 'id').map { r ->
                r + args + record(
                    out_ext: '',
                    output_prefix: "intermediate_seqkit_replace_${r.strandness}",
                )
            }
        )
    }

    if (!skip_seqkit_rmdup) {
        ch_reads_split = SEQKIT_RMDUP(
            ch_reads_split.map { r -> r + args + record(output_prefix: r.id) }
        ).map { r -> record(id: r.id, fastx: r.fastx) }
    }

    emit:
    // Regroup the files per sample, R1 first
    reads: Channel<PreprocessedReads> = ch_reads_split
        .join(ch_items.map { r -> record(id: r.id, sample_id: r.sample_id, single_end: r.single_end, strandness: r.strandness) }, by: 'id')
        .map { r -> tuple(r.sample_id, r.single_end ? 1 : 2, record(single_end: r.single_end, strandness: r.strandness, fastx: r.fastx)) }
        .groupBy()
        .map { key, items ->
            def reads = items.toSorted { i -> i.strandness }.collect { i -> i.fastx }.toList()
            record(id: key, single_end: items[0].single_end, reads: reads)
        }
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record PreprocessArgs {
    seqkit_sana_args: String?
    seqkit_pair_args: String?
    seqkit_seq_args: String?
    seqkit_replace_args: String?
    seqkit_rmdup_args: String?
}

record PreprocessedReads {
    id: String
    single_end: Boolean
    reads: List<Path>
}
