// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { SEQKIT_SANA } from '../../../modules/nf-core/seqkit/sana'
include { SEQKIT_PAIR } from '../../../modules/nf-core/seqkit/pair'

workflow FASTQ_SANITISE_SEQKIT {
    take:
    ch_reads // channel: [ val(meta), [ fastq ] ]

    main:
    // Add strandness information to meta. Several input items (e.g. lanes of one sample) can share the same
    // meta, so each item also gets a key derived from its input file paths (deterministic, hence resume-safe)
    // to tell them apart when the reads are joined back together.
    ch_reads_with_strandness = ch_reads.flatMap { meta, reads ->
        def item_key = (reads instanceof List ? reads : [reads]).collect { file -> file.toString() }.join(',').md5()
        if (meta.single_end) {
            if (reads instanceof List && reads.size() != 1) {
                error("Error: Check your meta.single_end value. Single-end reads should contain one file only.")
            }
            return [[meta + [strandness: 'single', item_key: item_key], reads]]
        }
        else {
            if (!(reads instanceof List) || reads.size() != 2) {
                error("Error: Check your meta.single_end value. Paired-end reads should contain two files; a forward and a reverse.")
            }
            return [[meta + [strandness: 'R1', item_key: item_key], reads[0]], [meta + [strandness: 'R2', item_key: item_key], reads[1]]]
        }
    }

    SEQKIT_SANA(ch_reads_with_strandness)

    ch_sanitized_reads = SEQKIT_SANA.out.reads
        .map { meta, fastq ->
            // Remove strandness and item_key from meta, and join each input item back on its own
            def clean_meta = meta.findAll { key, _value -> key != 'strandness' && key != 'item_key' }
            return [[clean_meta, meta.item_key], [meta.strandness, fastq]]
        }
        .groupTuple(by: 0)
        .map { item, strand_files ->
            // R1 first, then R2, as seqkit/pair takes them in this order
            return [item[0], strand_files.sort { strand_file -> strand_file[0] }.collect { strand_file -> strand_file[1] }]
        }
        .branch { meta, fastq ->
            single_end: meta.single_end
            return [meta, fastq]
            paired_end: !meta.single_end
            return [meta, fastq]
        }

    SEQKIT_PAIR(ch_sanitized_reads.paired_end)

    ch_reads = ch_sanitized_reads.single_end.mix(SEQKIT_PAIR.out.reads, SEQKIT_PAIR.out.unpaired_reads)

    emit:
    reads = ch_reads // channel: [ val(meta), [ fastq ] ]
}
