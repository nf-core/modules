// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Pseudoalignment and quantification with Salmon or Kallisto

nextflow.enable.types = true

include { SALMON_QUANT                        } from '../../../modules/nf-core/salmon/quant/main'
include { KALLISTO_QUANT                      } from '../../../modules/nf-core/kallisto/quant/main'

include { QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT } from '../quant_tximport_summarizedexperiment/main'

workflow QUANTIFY_PSEUDO_ALIGNMENT {
    take:
    samplesheet: Path
    reads: Channel<PseudoReads>
    index: Value<Path>
    transcript_fasta: Value<Path>
    gtf: Value<Path>
    gtf_id_attribute: String            // GTF gene ID attribute
    gtf_extra_attribute: String         // GTF alternative gene attribute (e.g. gene_name)
    pseudo_aligner: String              // kallisto or salmon
    kallisto_quant_fraglen: Integer?    // Estimated fragment length required by Kallisto in single-end mode
    kallisto_quant_fraglen_sd: Integer? // Estimated standard error for fragment length required by Kallisto in single-end mode
    skip_merge: Boolean                 // skip cross-sample merging, run tximport per-sample
    args: PseudoArgs

    main:

    // Quantify and merge counts across samples
    ch_quant_input = reads
        .combine(index: index)
        .combine(gtf: gtf)
        .combine(transcript_fasta: transcript_fasta)
        .map { r -> r + args }
    if (pseudo_aligner == 'salmon') {
        ch_pseudo_results = SALMON_QUANT(ch_quant_input).map { r ->
            record(id: r.id, results: r.results)
        }
    }
    else {
        kallisto_input = ch_quant_input.map { r ->
            r + record(
                fragment_length: kallisto_quant_fraglen,
                fragment_length_sd: kallisto_quant_fraglen_sd,
            )
        }

        ch_pseudo_results = KALLISTO_QUANT(kallisto_input).map { r ->
            record(id: r.id, results: r.results)
        }
    }

    // Post-process quantifications with tximport and SummarizedExperiment
    quant = QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT(
        samplesheet,
        ch_pseudo_results.map { r -> record(id: r.id, quants: r.results) },
        gtf,
        gtf_id_attribute,
        gtf_extra_attribute,
        pseudo_aligner,
        skip_merge,
        args,
    )

    emit:
    results: Channel<PseudoResults> = ch_pseudo_results
    tx2gene: Channel<PseudoTx2gene> = quant.tx2gene
    tximport: Channel<PseudoTximport> = quant.tximport
    merged_rds: Channel<PseudoMergedRds> = quant.merged_rds
}

record PseudoReads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record PseudoArgs {
    salmon_quant_args: String?
    kallisto_quant_args: String?
    tximeta_tximport_args: String?
}

record PseudoResults {
    id: String
    results: Path
}

record PseudoTx2gene {
    id: String
    tx2gene: Path
}

record PseudoTximport {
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

record PseudoMergedRds {
    id: String
    merged_gene_rds: Path
    merged_transcript_rds: Path
}
