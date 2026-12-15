// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FASTQ_FETCH_CLEAN_HOSTILE } from '../fastq_fetch_clean_hostile/main'
include { FASTQ_INDEX_FILTER_DEACON } from '../fastq_index_filter_deacon/main'

workflow FASTQ_DECONTAMINATE_DEACON_HOSTILE {
    take:
    ch_reads: Channel<ReadsSample>
    ch_fasta: Channel<FastaSample>?          // deacon only
    ch_reference: Channel<HostileReference>? // hostile only
    index_name: String?                      // hostile only
    decontaminator: String                   // 'hostile' or 'deacon'
    args: DecontaminateArgs

    main:
    // Fastq decontamination
    if (decontaminator == "hostile") {
        cleaned = FASTQ_FETCH_CLEAN_HOSTILE(
            ch_reads.map { r -> r + record(reads: r.reads.toSet()) },
            ch_reference,
            index_name,
            args,
        )
        reference = cleaned.reference
        filtered = cleaned.samples.map { r ->
            record(id: r.id, fastq_filtered: r.fastq, json: r.json, index: null, index_id: null, summary: null)
        }
    }
    else if (decontaminator == "deacon") {
        deacon = FASTQ_INDEX_FILTER_DEACON(
            ch_fasta.join(ch_reads, by: 'id'),
            args,
        )
        reference = channel.empty()
        filtered = deacon.map { r ->
            record(id: r.id, fastq_filtered: r.fastq_filtered, json: null, index: r.index, index_id: r.index_id, summary: r.summary)
        }
    }
    else {
        error("Unknown decontaminator '${decontaminator}'")
    }

    emit:
    samples: Channel<DecontaminatedSample> = filtered
    reference: Channel<HostileReference> = reference  // hostile only
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record FastaSample {
    id: String
    fasta: Path
}

record HostileReference {
    reference_name: String
    reference_dir: Path
}

record DecontaminateArgs {
    hostile_fetch_args: String?
    hostile_clean_args: String?
    deacon_index_args: String?
    deacon_filter_args: String?
}

record DecontaminatedSample {
    id: String
    fastq_filtered: Set<Path>
    json: Path?               // hostile only
    index: Path?              // deacon only
    index_id: String?         // deacon only
    summary: Path?            // deacon only
}
