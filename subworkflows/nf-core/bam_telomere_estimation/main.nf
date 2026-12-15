// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Estimate telomere length and content from aligned reads
//
// Length estimation: telseq (short reads) or telogator2 (long reads)
// Content profiling: telomerehunter (optional, independent of length estimation)

nextflow.enable.types = true

include { TELSEQ                             } from '../../../modules/nf-core/telseq/main'
include { TELOMEREHUNTER                     } from '../../../modules/nf-core/telomerehunter/main'
include { TELOGATOR2                         } from '../../../modules/nf-core/telogator2/main'
include { CUSTOM_SUMMARISETELOMEREESTIMATION } from '../../../modules/nf-core/custom/summarisetelomereestimation/main'

workflow BAM_TELOMERE_ESTIMATION {
    take:
    ch_reads: Channel<TelomereSample>
    fasta: Value<FastaFai>
    cytoband: Path?
    run_telomerehunter: Boolean
    length_estimator: String?
    args: TelomereArgs

    main:
    ch_reads_validated = ch_reads.map { r ->
        def category = length_estimator ?: r.data_type
        if (!(category in ['short', 'long'])) {
            error("Invalid data_type '${category}' for sample ${r.id}. Must be 'short' or 'long'.")
        }
        r + record(data_type: category)
    }

    ch_short_reads = ch_reads_validated.filter { r -> r.data_type == 'short' }
    ch_long_reads = ch_reads_validated.filter { r -> r.data_type == 'long' }

    ch_telseq = TELSEQ(
        ch_short_reads
            .combine(fasta)
            .map { r, ref -> r + ref + args + record(bam: r.reads, bai: r.reads_index) }
    )

    ch_telogator2 = TELOGATOR2(
        ch_long_reads.combine(fasta).map { r, ref -> r + ref + args }
    )

    ch_length_tsv = ch_telseq
        .map { r -> record(id: r.id, length_tsv: r.output, length_tool: 'telseq') }
        .mix(ch_telogator2.map { r -> record(id: r.id, length_tsv: r.tlens, length_tool: 'telogator2') })

    ch_th_input = ch_reads_validated
        .filter { _r -> run_telomerehunter }
        .combine(fasta)
        .map { r, ref ->
            r + ref + args + record(
                tumor_bam: r.reads,
                tumor_bai: r.reads_index,
                cytoband: cytoband,
            )
        }

    ch_telomerehunter = TELOMEREHUNTER(ch_th_input)

    ch_content_tsv = ch_telomerehunter.map { r ->
        record(id: r.id, content_tsv: r.summary, tumor: r.tumor, control: r.control)
    }

    // Left join: every length result is kept, content is attached when present.
    // Ids are unique per side (one length tool and one telomerehunter run per sample).
    // Content-only records from the join have no length_tsv and are dropped.
    ch_summary_input = ch_length_tsv
        .join(ch_content_tsv, by: 'id', remainder: true)
        .filter { r -> r.length_tsv != null }

    ch_summary = CUSTOM_SUMMARISETELOMEREESTIMATION(ch_summary_input)

    emit:
    length_tsv: Channel<LengthTsv> = ch_length_tsv
    content_tsv: Channel<ContentTsv> = ch_content_tsv
    summary: Channel<TelomereSummary> = ch_summary
    telogator2: Channel<Telogator2Output> = ch_telogator2.map { r -> record(id: r.id, plots: r.plots, stats: r.stats) }
}

record TelomereSample {
    id: String
    data_type: String
    reads: Path
    reads_index: Path
    bed: Path?
    control_bam: Path?
    control_bai: Path?
}

record FastaFai {
    fasta: Path
    fai: Path
}

record TelomereArgs {
    telseq_args: String?
    telomerehunter_args: String?
    telogator2_args: String?
}

record LengthTsv {
    id: String
    length_tsv: Path
    length_tool: String
}

record ContentTsv {
    id: String
    content_tsv: Path
    tumor: Path
    control: Path?
}

record TelomereSummary {
    id: String
    summary: Path
}

record Telogator2Output {
    id: String
    plots: Set<Path>
    stats: Path
}
