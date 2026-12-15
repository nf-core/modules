// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Perform differential analysis

nextflow.enable.types = true

include { LIMMA_DIFFERENTIAL                    } from '../../../modules/nf-core/limma/differential/main'
include { LIMMA_DIFFERENTIAL as LIMMA_NORM      } from '../../../modules/nf-core/limma/differential/main'
include { DESEQ2_DIFFERENTIAL                   } from '../../../modules/nf-core/deseq2/differential/main'
include { DESEQ2_DIFFERENTIAL as DESEQ2_NORM    } from '../../../modules/nf-core/deseq2/differential/main'
include { PROPR_PROPD                           } from '../../../modules/nf-core/propr/propd/main'
include { CUSTOM_FILTERDIFFERENTIALTABLE        } from '../../../modules/nf-core/custom/filterdifferentialtable/main'
include { VARIANCEPARTITION_DREAM               } from '../../../modules/nf-core/variancepartition/dream/main'
include { VARIANCEPARTITION_DREAM as DREAM_NORM } from '../../../modules/nf-core/variancepartition/dream/main'

workflow ABUNDANCE_DIFFERENTIAL_FILTER {
    take:
    // Things we may need to iterate
    ch_input: Channel<AbundanceInput>

    // Workflow-wide things, we don't need to iterate; matched to ch_input by id
    ch_samplesheet: Channel<Samplesheet>
    ch_transcript_lengths: Channel<TranscriptLengths>
    ch_control_features: Channel<ControlFeatures>
    ch_contrasts: Channel<Contrast>
    args: DifferentialArgs

    main:

    // Samplesheet with the optional transcript lengths and control features (unmatched sides stay absent)
    ch_samplesheet_with_control = ch_samplesheet
        .join(ch_transcript_lengths, by: 'id', remainder: true)
        .join(ch_control_features, by: 'id', remainder: true)

    // Matrix with its samplesheet; matrices without one are dropped
    ch_prepared = ch_input
        .map { r ->
            if (!(r.analysis_method in ['deseq2', 'limma', 'propd', 'dream'])) {
                error("Unsupported differential method: ${r.analysis_method}")
            }
            r
        }
        .join(ch_samplesheet_with_control, by: 'id')
        .filter { r -> r.samplesheet != null }

    // Cross matrices and contrasts to run differential analysis for every combination; the id merges both ids and the key adds the method
    inputs = ch_prepared
        .join(ch_contrasts, by: 'id')
        .map { r ->
            def merged_id = r.contrast_id && r.contrast_id != r.id ? "${r.contrast_id}_${r.id}" : r.id
            r + record(
                id: "${merged_id}_${r.analysis_method}",
                output_prefix: merged_id,
                contrast_variable: r.variable,
                counts: r.abundance,
            )
        }

    // We only need a normalised matrix from one contrast. The reason we don't
    // simply use the first output from DIFFERENTIAL modules is that depending
    // on the contrast setting etc, these modules may subset matrices, hence
    // not returning the full normalized matrix as NORM modules would do.
    // The first contrast is the first one that reaches this workflow for the matrix.
    ch_first_contrast = ch_contrasts
        .map { c -> tuple(c.id, c) }
        .groupBy()
        .map { _id, items -> items.toSorted { c -> tuple(c.contrast_id, c.variable, c.reference, c.target) }[0] }

    norm_inputs = ch_prepared
        .join(ch_first_contrast, by: 'id')
        .map { r ->
            r + record(
                id: "${r.id}_${r.analysis_method}",
                output_prefix: r.id,
                contrast_variable: r.variable,
                counts: r.abundance,
            )
        }

    // NOTE that we run LIMMA_NORM just once to generate a normalised matrix.
    // As explained above, this is done to avoid obtaining a subset matrix
    // from LIMMA_DIFFERENTIAL.

    // Also NOTE that LIMMA_DIFFERENTIAL don't use the normalized matrix from
    // LIMMA_NORM directly. It internally runs normalization + DE analysis.

    limma_norm = LIMMA_NORM(
        norm_inputs
            .filter { r -> r.analysis_method == 'limma' }
            .map { r ->
                r + record(intensities: r.counts, limma_differential_args: args.limma_norm_args)
            }
    )

    limma = LIMMA_DIFFERENTIAL(
        inputs
            .filter { r -> r.analysis_method == 'limma' }
            .map { r -> r + args + record(intensities: r.counts) }
    )

    // NOTE that we run DESEQ2_NORM just once to generate a normalised matrix.
    // As explained above, this is done to avoid obtaining a subset matrix
    // from DESEQ2_DIFFERENTIAL.

    // Also NOTE that DESEQ2_DIFFERENTIAL don't use the normalized matrix from
    // DESEQ2_NORM directly. It internally runs normalization + DE analysis.

    deseq2_norm = DESEQ2_NORM(
        norm_inputs
            .filter { r -> r.analysis_method == 'deseq2' }
            .map { r ->
                r + record(
                    control_genes_file: r.control_features,
                    transcript_lengths_file: r.transcript_lengths,
                    deseq2_differential_args: args.deseq2_norm_args,
                )
            }
    )

    deseq2 = DESEQ2_DIFFERENTIAL(
        inputs
            .filter { r -> r.analysis_method == 'deseq2' }
            .map { r ->
                r + args + record(
                    control_genes_file: r.control_features,
                    transcript_lengths_file: r.transcript_lengths,
                )
            }
    )

    // NOTE that this method don't rely on normalization, hence it does
    // not produce a normalized matrix.

    propd = PROPR_PROPD(
        inputs
            .filter { r -> r.analysis_method == 'propd' }
            .map { r ->
                if (r.variable == null || r.reference == null || r.target == null) {
                    error("propd requires a contrast variable, reference and target for '${r.id}'")
                }
                r + args
            }
    )

    // NOTE that we run DREAM_NORM just once to generate a normalised matrix.
    // As explained above, this is done to avoid obtaining a subset matrix
    // from VARIANCEPARTITION_DREAM.

    // Also NOTE that VARIANCEPARTITION_DREAM don't use the normalized matrix from
    // DREAM_NORM directly. It internally runs normalization + DE analysis.

    dream_norm = DREAM_NORM(
        norm_inputs
            .filter { r -> r.analysis_method == 'dream' }
            .map { r -> r + record(variancepartition_dream_args: args.dream_norm_args) }
    )

    dream = VARIANCEPARTITION_DREAM(
        inputs
            .filter { r -> r.analysis_method == 'dream' }
            .map { r -> r + args }
    )

    ch_results = deseq2
        .map { r ->
            record(id: r.id, results: r.results, adjacency: null, model: r.model, size_factors: r.size_factors, dispersion_plot: r.dispersion_plot_png, md_plot: null, rdata: r.rdata, session_info: r.session_info)
        }
        .mix(
            limma.map { r ->
                record(id: r.id, results: r.results, adjacency: null, model: r.model, size_factors: null, dispersion_plot: null, md_plot: r.md_plot, rdata: r.rdata, session_info: r.session_info)
            }
        )
        .mix(
            propd.map { r ->
                record(id: r.id, results: r.results_genewise, adjacency: r.adjacency, model: null, size_factors: null, dispersion_plot: null, md_plot: null, rdata: null, session_info: null)
            }
        )
        .mix(
            dream.map { r ->
                record(id: r.id, results: r.results, adjacency: null, model: r.model, size_factors: null, dispersion_plot: null, md_plot: null, rdata: null, session_info: null)
            }
        )

    // The variance stabilised matrices (rlog and vst) of a DESeq2 run fold into one record
    ch_normalised_matrix = deseq2_norm
        .map { r -> record(id: r.id, normalised_matrix: r.normalised_counts, rlog_counts: r.rlog_counts, vst_counts: r.vst_counts) }
        .mix(limma_norm.map { r -> record(id: r.id, normalised_matrix: r.normalised_counts, rlog_counts: null, vst_counts: null) })
        .mix(dream_norm.map { r -> record(id: r.id, normalised_matrix: r.normalised_counts, rlog_counts: null, vst_counts: null) })

    // Filter differential results
    ch_filtered = CUSTOM_FILTERDIFFERENTIALTABLE(
        ch_results
            .join(inputs, by: 'id')
            .map { r ->
                r + getDifferentialMethodParams(r.analysis_method) + record(input_file: r.results)
            }
    )

    emit:
    // One record per matrix, contrast and method; fields a method does not produce are null
    results: Channel<DifferentialResult> = ch_results
        .join(ch_filtered, by: 'id')
        .join(inputs, by: 'id')
        .map { r ->
            record(
                id: r.output_prefix,
                method: r.analysis_method,
                results_genewise: r.results,
                results_genewise_filtered: r.filtered,
                adjacency: r.adjacency,
                model: r.model,
                size_factors: r.size_factors,
                dispersion_plot: r.dispersion_plot,
                md_plot: r.md_plot,
                rdata: r.rdata,
                session_info: r.session_info,
            )
        }
    normalised: Channel<NormalisedMatrix> = ch_normalised_matrix
        .join(norm_inputs, by: 'id')
        .map { r ->
            record(id: r.output_prefix, method: r.analysis_method, normalised_matrix: r.normalised_matrix, rlog_counts: r.rlog_counts, vst_counts: r.vst_counts)
        }
}

def getDifferentialMethodParams(differential_method: String) -> DifferentialMethodParams {
    if (differential_method == 'deseq2') {
        return record(logfc_column: 'log2FoldChange', fc_cardinality: '>=', stat_column: 'padj', stat_cardinality: '<=')
    }
    if (differential_method == 'limma' || differential_method == 'dream') {
        return record(logfc_column: 'logFC', fc_cardinality: '>=', stat_column: 'adj.P.Val', stat_cardinality: '<=')
    }
    if (differential_method == 'propd') {
        return record(logfc_column: 'LFC', fc_cardinality: '>=', stat_column: 'significant', stat_cardinality: '<=')
    }
    error("Unsupported differential method: ${differential_method}")
    // not reached: error() stops the run, but the typed return needs a value
    return null
}

record AbundanceInput {
    id: String
    abundance: Path
    analysis_method: String
    fc_threshold: Float
    stat_threshold: Float
}

record Samplesheet {
    id: String
    samplesheet: Path
}

record TranscriptLengths {
    id: String
    transcript_lengths: Path
}

record ControlFeatures {
    id: String
    control_features: Path
}

// One contrast of the abundance matrix with the same id
record Contrast {
    id: String
    contrast_id: String?
    variable: String?
    reference: String?
    target: String?
    formula: String?
    comparison: String?
}

record DifferentialArgs {
    limma_norm_args: String?
    limma_differential_args: String?
    deseq2_norm_args: String?
    deseq2_differential_args: String?
    propr_propd_args: String?
    dream_norm_args: String?
    variancepartition_dream_args: String?
}

record DifferentialResult {
    id: String
    method: String
    results_genewise: Path
    results_genewise_filtered: Path
    adjacency: Path?
    model: Path?
    size_factors: Path?
    dispersion_plot: Path?
    md_plot: Path?
    rdata: Path?
    session_info: Path?
}

record NormalisedMatrix {
    id: String
    method: String
    normalised_matrix: Path?
    rlog_counts: Path?
    vst_counts: Path?
}

record DifferentialMethodParams {
    logfc_column: String
    fc_cardinality: String
    stat_column: String
    stat_cardinality: String
}
