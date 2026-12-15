// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { PRINSEQPLUSPLUS } from '../../../modules/nf-core/prinseqplusplus/main'
include { BBMAP_BBDUK     } from '../../../modules/nf-core/bbmap/bbduk/main'
include { FASTP           } from '../../../modules/nf-core/fastp/main'

workflow FASTQ_COMPLEXITY_FILTER {
    take:
    ch_reads: Channel<ReadsSample>
    complexity_filter_tool: String // one of: prinseqplusplus, bbduk, fastp
    args: ComplexityFilterArgs

    main:
    // Each tool ignores the save flags of the others
    ch_input = ch_reads.map { r ->
        r + args + record(
            save_matched: false,
            save_singletons: false,
            save_stats: false,
            save_hists: false,
            save_kmers: false,
            save_side: false,
            discard_trimmed_pass: false,
            save_trimmed_fail: false,
            save_merged: false,
        )
    }

    if (complexity_filter_tool == 'prinseqplusplus') {
        ch_filtered = PRINSEQPLUSPLUS(ch_input).map { r ->
            record(id: r.id, filtered_reads: r.good_reads, log: r.log, report: null)
        }
    }
    else if (complexity_filter_tool == 'bbduk') {
        ch_filtered = BBMAP_BBDUK(ch_input).map { r ->
            record(id: r.id, filtered_reads: r.reads, log: null, report: null)
        }
    }
    else if (complexity_filter_tool == 'fastp') {
        ch_filtered = FASTP(ch_input).map { r ->
            record(id: r.id, filtered_reads: r.reads, log: r.log, report: r.html)
        }
    }
    else {
        error('Please choose one of the available complexity filtering tools: ["prinseqplusplus", "bbduk", "fastp"]')
    }

    emit:
    filtered: Channel<FilteredReads> = ch_filtered
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record ComplexityFilterArgs {
    prinseqplusplus_args: String?
    bbmap_bbduk_args: String?
    fastp_args: String?
}

record FilteredReads {
    id: String
    filtered_reads: Set<Path>
    log: Path?
    report: Path?
}
