// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Gene/transcript quantification with RSEM

nextflow.enable.types = true

include { RSEM_CALCULATEEXPRESSION            } from '../../../modules/nf-core/rsem/calculateexpression/main'
include { CUSTOM_RSEMMERGECOUNTS              } from '../../../modules/nf-core/custom/rsemmergecounts/main'
include { SENTIEON_RSEMCALCULATEEXPRESSION    } from '../../../modules/nf-core/sentieon/rsemcalculateexpression/main'

include { QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT } from '../quant_tximport_summarizedexperiment/main'

workflow QUANTIFY_RSEM {
    take:
    samplesheet: Path
    reads: Channel<RsemReads>   // FASTQ or BAM files
    index: Value<Path>          // RSEM index
    gtf: Value<Path>
    gtf_id_attribute: String    // GTF gene ID attribute
    gtf_extra_attribute: String // GTF alternative gene attribute (e.g. gene_name)
    use_sentieon_star: Boolean  // use Sentieon-accelerated STAR (FASTQ mode only)
    skip_merge: Boolean         // skip cross-sample merging, run tximport per-sample
    args: RsemArgs

    main:

    // Quantify reads with RSEM
    ch_rsem_in = reads.combine(index: index).map { r -> r + args }

    if (use_sentieon_star) {
        ch_rsem_out = SENTIEON_RSEMCALCULATEEXPRESSION(ch_rsem_in)
    }
    else {
        ch_rsem_out = RSEM_CALCULATEEXPRESSION(ch_rsem_in)
    }

    ch_counts = ch_rsem_out.map { r ->
        record(id: r.id, counts_gene: r.counts_gene, counts_transcript: r.counts_transcript, stat: r.stat, logs: r.logs)
    }

    // Merge counts across samples (only when not skipping merge)
    if (!skip_merge) {
        // Sorted by name for a stable cache key; the script globs the
        // staged directory, so order doesn't affect output. No merge runs
        // when there are no samples, since collect() emits [] on an empty channel.
        ch_merged = CUSTOM_RSEMMERGECOUNTS(
            ch_counts
                .collect()
                .flatMap { results ->
                    results.size() > 0
                        ? [record(
                            id: 'all_samples',
                            genes: results.toSorted { r -> r.counts_gene.name }.collect { r -> r.counts_gene }.toSet(),
                            isoforms: results.toSorted { r -> r.counts_transcript.name }.collect { r -> r.counts_transcript }.toSet(),
                        )]
                        : []
                }
        )
    }
    else {
        ch_merged = channel.empty()
    }

    // Post-process quantifications with tximport and SummarizedExperiment
    quant = QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT(
        samplesheet,
        ch_counts.map { r -> record(id: r.id, quants: r.counts_transcript) },
        gtf,
        gtf_id_attribute,
        gtf_extra_attribute,
        'rsem',
        skip_merge,
        args,
    )

    emit:
    counts: Channel<RsemCounts> = ch_counts
    merged: Channel<RsemMerged> = ch_merged
    tx2gene: Channel<RsemTx2gene> = quant.tx2gene
    tximport: Channel<RsemTximport> = quant.tximport
    merged_rds: Channel<RsemMergedRds> = quant.merged_rds
}

record RsemReads {
    id: String
    strandedness: String?
    single_end: Boolean?
    reads: List<Path>
}

record RsemArgs {
    rsem_calculateexpression_args: String?
    sentieon_rsemcalculateexpression_args: String?
    tximeta_tximport_args: String?
}

record RsemCounts {
    id: String
    counts_gene: Path
    counts_transcript: Path
    stat: Path
    logs: Path?
}

record RsemMerged {
    id: String
    counts_gene: Path
    tpm_gene: Path
    counts_transcript: Path
    tpm_transcript: Path
    genes_long: Path
    isoforms_long: Path
}

record RsemTx2gene {
    id: String
    tx2gene: Path
}

record RsemTximport {
    id: String
    tx2gene_augmented: Path
    tpm_gene: Path
    counts_gene: Path
    lengths_gene: Path
    counts_gene_length_scaled: Path
    counts_gene_scaled: Path
    tpm_transcript: Path
    counts_transcript: Path
    counts_transcript_scaled: Path
    counts_transcript_dtu_scaled: Path
    lengths_transcript: Path
}

record RsemMergedRds {
    id: String
    merged_gene_rds: Path
    merged_transcript_rds: Path
}
