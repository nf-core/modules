// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { KRAKEN2_KRAKEN2                } from '../../../modules/nf-core/kraken2/kraken2/main'
include { KRAKENTOOLS_EXTRACTKRAKENREADS } from '../../../modules/nf-core/krakentools/extractkrakenreads/main'

workflow FASTQ_EXTRACT_KRAKEN_KRAKENTOOLS {
    take:
    ch_reads: Channel<Reads>
    db: Value<Path>
    taxid: String
    args: KrakenExtractArgs

    main:
    ch_reads
        .map { r -> r.id }
        .collect()
        .subscribe { ids ->
            if (ids.size() != ids.toSet().size()) {
                error("FASTQ_EXTRACT_KRAKEN_KRAKENTOOLS: input channel 'ch_reads' has duplicate ids; ids must be unique.")
            }
        }

    ch_kraken = KRAKEN2_KRAKEN2(
        ch_reads
            .combine(db: db)
            .map { r -> r + args + record(save_output_fastqs: true, save_reads_assignment: true) }
    )

    ch_extract_input = ch_kraken.join(ch_reads, by: 'id', remainder: true)

    // Assignment, classified fastq and report come from one module record, so no join is needed
    ch_extract_input.subscribe { r ->
        if (r.single_end == null || r.report == null || r.classified_reads_assignment == null || r.classified_reads_fastq == null || r.classified_reads_fastq.isEmpty()) {
            error("FASTQ_EXTRACT_KRAKEN_KRAKENTOOLS: kraken2 outputs have an unmatched element for id '${r.id}'.")
        }
    }

    ch_extracted = KRAKENTOOLS_EXTRACTKRAKENREADS(
        ch_extract_input.map { r ->
            r + record(
                taxid: taxid,
                classified_reads_fastq: r.classified_reads_fastq.toSorted { f -> f.name },
                krakentools_extractkrakenreads_args: args.krakentools_extractkrakenreads_args,
            )
        }
    )

    emit:
    extracted: Channel<KrakenExtract> = ch_extracted.join(ch_kraken.map { r -> record(id: r.id, kraken2_report: r.report) }, by: 'id')
}

record Reads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record KrakenExtractArgs {
    kraken2_kraken2_args: String?
    pigz_args: String?
    krakentools_extractkrakenreads_args: String?
}

record KrakenExtract {
    id: String
    kraken2_report: Path
    extracted_kraken2_reads: Set<Path>
}
