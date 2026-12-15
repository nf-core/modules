// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Quantification post-processing with tximport and SummarizedExperiment

nextflow.enable.types = true

include { CUSTOM_TX2GENE                                                     } from '../../../modules/nf-core/custom/tx2gene/main'
include { TXIMETA_TXIMPORT                                                   } from '../../../modules/nf-core/tximeta/tximport/main'

include { SUMMARIZEDEXPERIMENT_SUMMARIZEDEXPERIMENT as SE_GENE_UNIFIED       } from '../../../modules/nf-core/summarizedexperiment/summarizedexperiment/main'
include { SUMMARIZEDEXPERIMENT_SUMMARIZEDEXPERIMENT as SE_TRANSCRIPT_UNIFIED } from '../../../modules/nf-core/summarizedexperiment/summarizedexperiment/main'

workflow QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT {
    take:
    samplesheet: Path
    quant_results: Channel<QuantResult>
    gtf: Value<Path>
    gtf_id_attribute: String
    gtf_extra_attribute: String
    quant_type: String
    skip_merge: Boolean
    args: TximportArgs

    main:

    // Build tx2gene from the GTF and the sample with the lowest staged name, so the cache key is stable across -resume.
    // collect() plus an index is needed because every result must be seen to pick it; skipped when there are no quant results.
    ch_tx2gene_quants = quant_results
        .collect()
        .flatMap { results ->
            results.size() > 0 ? [results.toSorted { r -> r.quants.name }[0].quants] : []
        }

    ch_tx2gene = CUSTOM_TX2GENE(
        ch_tx2gene_quants.combine(gtf).map { quant, gtf_file ->
            record(
                id: 'tx2gene',
                gtf: gtf_file,
                quants: [quant].toSet(),
                quant_type: quant_type,
                gene_id: gtf_id_attribute,
                extra: gtf_extra_attribute,
                output_prefix: "${quant_type}.merged",
            )
        }
    )

    // Import and summarize quantifications with tximport
    // In per-sample mode, run once per sample instead of collecting all
    //
    // Sorted by name for a stable cache key; the R script derives sample
    // identity from staged file names, not list position.
    if (skip_merge) {
        ch_tximport_input = quant_results.map { r ->
            record(id: r.id, quants: [r.quants].toSet())
        }
    }
    else {
        ch_tximport_input = quant_results
            .collect()
            .flatMap { results ->
                results.size() > 0
                    ? [record(id: 'all_samples', quants: results.toSorted { r -> r.quants.name }.collect { r -> r.quants }.toSet())]
                    : []
            }
    }

    def tximport_opts = args + record(quant_type: quant_type, output_prefix: "${quant_type}.merged")

    ch_tximport = TXIMETA_TXIMPORT(
        ch_tximport_input.combine(ch_tx2gene).map { r, t ->
            r + tximport_opts + record(tx2gene: t.tx2gene)
        }
    )

    ch_merged_rds = channel.empty()

    // Build SummarizedExperiment objects (only when merging)
    if (!skip_merge) {
        // Build gene-level SummarizedExperiment
        ch_gene_se = SE_GENE_UNIFIED(
            ch_tximport.combine(ch_tx2gene).map { r, t ->
                r + record(
                    matrix_files: [r.counts_gene, r.counts_gene_length_scaled, r.counts_gene_scaled, r.lengths_gene, r.tpm_gene],
                    rowdata: t.tx2gene,
                    coldata: samplesheet,
                    summarizedexperiment_summarizedexperiment_args: '--assay_names counts,counts_length_scaled,counts_scaled,lengths,tpm',
                    output_prefix: "${r.id}_gene",
                )
            }
        )

        // Build transcript-level SummarizedExperiment
        ch_transcript_se = SE_TRANSCRIPT_UNIFIED(
            ch_tximport.map { r ->
                r + record(
                    matrix_files: [r.counts_transcript, r.counts_transcript_scaled, r.counts_transcript_dtu_scaled, r.lengths_transcript, r.tpm_transcript],
                    rowdata: r.tx2gene_augmented,
                    coldata: samplesheet,
                    summarizedexperiment_summarizedexperiment_args: '--assay_names counts,counts_scaled,counts_dtu_scaled,lengths,tpm',
                    output_prefix: "${r.id}_transcript",
                )
            }
        )

        ch_merged_rds = ch_gene_se
            .map { r -> record(id: r.id, merged_gene_rds: r.rds) }
            .join(ch_transcript_se.map { r -> record(id: r.id, merged_transcript_rds: r.rds) }, by: 'id', remainder: true)

        ch_merged_rds.subscribe { r ->
            if (r.merged_gene_rds == null || r.merged_transcript_rds == null) {
                error("QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT: gene and transcript SummarizedExperiment outputs have an unmatched element for id '${r.id}'.")
            }
        }
    }

    emit:
    tx2gene: Channel<Tx2gene> = ch_tx2gene
    tximport: Channel<Tximport> = ch_tximport
    merged_rds: Channel<MergedRds> = ch_merged_rds
}

record QuantResult {
    id: String
    quants: Path
}

record TximportArgs {
    tximeta_tximport_args: String?
}

record Tx2gene {
    id: String
    tx2gene: Path
}

record Tximport {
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

record MergedRds {
    id: String
    merged_gene_rds: Path
    merged_transcript_rds: Path
}
