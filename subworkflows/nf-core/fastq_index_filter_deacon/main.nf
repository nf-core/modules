// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { DEACON_INDEX  } from '../../../modules/nf-core/deacon/index/main'
include { DEACON_FILTER } from '../../../modules/nf-core/deacon/filter/main'

workflow FASTQ_INDEX_FILTER_DEACON {
    take:
    ch_fasta_reads: Channel<FastaReadsSample>
    args: DeaconArgs

    main:
    // Check if fastqs are single-end or paired-end
    ch_checked = ch_fasta_reads.map { r ->
        if (r.single_end && r.reads.size() != 1) {
            error("Error: Check your single_end value. Single-end reads should contain one file only.")
        }
        if (!r.single_end && r.reads.size() != 2) {
            error("Error: Check your single_end value. Paired-end reads should contain two files; a forward and a reverse.")
        }
        return r
    }

    // Extract unique references; pre-built Deacon indexes (*.idx) are used as they are
    // This ensures each unique FASTA reference is indexed only once
    ch_unique_references = ch_checked
        .map { r -> r.fasta }
        .unique()

    ch_prebuilt = ch_unique_references
        .filter { reference -> reference.name.endsWith('.idx') }
        .map { index -> record(fasta_id: index.baseName, index: index) }

    // Index unique FASTA files only
    ch_built = DEACON_INDEX(
        ch_unique_references
            .filter { reference -> !reference.name.endsWith('.idx') }
            .map { fasta -> record(id: fasta.baseName, fasta: fasta, deacon_index_args: args.deacon_index_args) }
    ).map { r -> record(fasta_id: r.id, index: r.index) }

    // Match indexes back to original samples using reference file base name
    ch_indexes = ch_built.mix(ch_prebuilt)

    ch_reads_with_index = ch_checked
        .map { r -> record(id: r.id, reads: r.reads, fasta_id: r.fasta.baseName) }
        .join(ch_indexes, by: 'fasta_id')

    // Filter reads using the matched index
    ch_filtered = DEACON_FILTER(
        ch_reads_with_index.map { r -> r + args }
    )

    emit:
    filtered: Channel<DeaconFiltered> = ch_filtered
        .join(ch_reads_with_index.map { r -> record(id: r.id, index: r.index, index_id: r.index.baseName) }, by: 'id')
        .map { r ->
            record(id: r.id, index: r.index, index_id: r.index_id, fastq_filtered: r.fastq_filtered, summary: r.log)
        }
}

record FastaReadsSample {
    id: String
    single_end: Boolean
    fasta: Path         // reference fasta, or a pre-built deacon index (*.idx)
    reads: List<Path>
}

record DeaconArgs {
    deacon_index_args: String?
    deacon_filter_args: String?
}

record DeaconFiltered {
    id: String
    index: Path
    index_id: String
    fastq_filtered: Set<Path>
    summary: Path
}
