// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { FASTQ_SANITISE_SEQKIT } from '../fastq_sanitise_seqkit'
include { SEQKIT_SEQ            } from '../../../modules/nf-core/seqkit/seq'
include { SEQKIT_REPLACE        } from '../../../modules/nf-core/seqkit/replace'
include { SEQKIT_RMDUP          } from '../../../modules/nf-core/seqkit/rmdup'

workflow FASTQ_PREPROCESS_SEQKIT {
    take:
    ch_reads // channel: [ val(meta), [ fastq ] ]
    skip_seqkit_sana_pair // boolean
    skip_seqkit_seq // boolean
    skip_seqkit_replace // boolean
    skip_seqkit_rmdup // boolean

    main:
    if (!skip_seqkit_sana_pair) {
        FASTQ_SANITISE_SEQKIT(ch_reads)
        ch_reads = FASTQ_SANITISE_SEQKIT.out.reads
    }

    // Split paired-end reads and add strandedness to meta. Several input items (e.g. lanes of one sample)
    // can share the same meta, so each item also gets a key derived from its input file paths (deterministic,
    // hence resume-safe) to tell them apart when the reads are joined back together.
    ch_reads_split = ch_reads.flatMap { meta, reads ->
        def item_key = (reads instanceof List ? reads : [reads]).collect { file -> file.toString() }.join(',').md5()
        if (meta.single_end) {
            if (reads instanceof List && reads.size() != 1) {
                error("Error: Check your meta.single_end value. Single-end reads should contain one file only.")
            }
            return [[meta + [strandness: 'single', item_key: item_key], reads]]
        }
        else {
            if (!(reads instanceof List) || reads.size() != 2) {
                error("Error: Check your meta.single_end value. Paired-end data should have exactly 2 files.")
            }
            return [[meta + [strandness: 'R1', item_key: item_key], reads[0]], [meta + [strandness: 'R2', item_key: item_key], reads[1]]]
        }
    }

    if (!skip_seqkit_seq) {
        SEQKIT_SEQ(ch_reads_split)
        ch_reads_split = SEQKIT_SEQ.out.fastx
    }

    if (!skip_seqkit_replace) {
        SEQKIT_REPLACE(ch_reads_split, '')
        ch_reads_split = SEQKIT_REPLACE.out.fastx
    }

    if (!skip_seqkit_rmdup) {
        SEQKIT_RMDUP(ch_reads_split)
        ch_reads_split = SEQKIT_RMDUP.out.fastx
    }

    ch_reads = ch_reads_split
        .map { meta, fastq ->
            // Remove strandness and item_key from meta, and join each input item back on its own
            def clean_meta = meta.findAll { key, _value -> key != 'strandness' && key != 'item_key' }
            return [[clean_meta, meta.item_key], [meta.strandness, fastq]]
        }
        .groupTuple(by: 0)
        .map { item, strand_files ->
            def meta = item[0]
            if (meta.single_end) {
                return [meta, strand_files[0][1]]
            }
            else {
                // R1 first, then R2
                def sorted_files = strand_files.sort { strand_file -> strand_file[0] }.collect { strand_file -> strand_file[1] }
                return [meta, sorted_files]
            }
        }

    emit:
    reads = ch_reads // channel: [ val(meta), [ fastq ] ]
}
