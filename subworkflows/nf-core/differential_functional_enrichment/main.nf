// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Perform enrichment analysis

nextflow.enable.types = true

include { GPROFILER2_GOST          } from '../../../modules/nf-core/gprofiler2/gost/main'
include { CUSTOM_TABULARTOGSEAGCT  } from '../../../modules/nf-core/custom/tabulartogseagct/main'
include { CUSTOM_TABULARTOGSEACLS  } from '../../../modules/nf-core/custom/tabulartogseacls/main'
include { CUSTOM_TABULARTOGSEACHIP } from '../../../modules/nf-core/custom/tabulartogseachip/main'
include { GSEA_GSEA                } from '../../../modules/nf-core/gsea/gsea/main'
include { PROPR_GREA               } from '../../../modules/nf-core/propr/grea/main'
include { DECOUPLER_DECOUPLER      } from '../../../modules/nf-core/decoupler/decoupler/main'

workflow DIFFERENTIAL_FUNCTIONAL_ENRICHMENT {
    take:
    // input data for functional analysis
    // Note that genesets and background are optional depending on the method
    ch_input: Channel<EnrichmentInput>
    // GSEA is the only method that takes expression data, so these files are only needed for it
    ch_contrasts: Channel<ContrastSet>
    ch_samplesheet: Channel<SampleSheet>
    ch_featuresheet: Channel<FeatureSheet>
    args: EnrichmentArgs

    main:
    // Reorganize the input to match the modules' input organization
    ch_input_for_other = ch_input.join(ch_featuresheet, by: 'id')

    // GSEA uses the contrast variable, so only keep contrasts where it is present
    ch_contrasts_transposed = ch_contrasts
        .flatMap { c ->
            (0..<c.contrasts.size()).collect { i ->
                record(
                    id: c.id,
                    contrast_id: c.contrasts[i].id,
                    variable: c.variable[i],
                    reference: c.reference[i],
                    target: c.target[i],
                )
            }
        }
        .filter { c -> c.variable?.trim() }

    // In the case of GSEA, it needs additional files coming from other channels that other methods don't use.
    // Each input/contrast combination gets a composite id (<contrast>_<input>)
    ch_input_for_gsea = ch_input
        .filter { i -> i.method == 'gsea' }
        .join(ch_samplesheet.join(ch_featuresheet, by: 'id'), by: 'id')
        .join(ch_contrasts_transposed, by: 'id')
        .map { r ->
            def id = r.contrast_id == r.id ? r.id : "${r.contrast_id}_${r.id}"
            r + record(id: id, input_id: r.id)
        }

    gprofiler2 = GPROFILER2_GOST(
        ch_input_for_other
            .filter { r -> r.method == 'gprofiler2' }
            .map { r ->
                r + args + record(
                    de_file: r.input,
                    gmt_file: r.genesets,
                    background_file: r.background,
                )
            }
    )

    gct = CUSTOM_TABULARTOGSEAGCT(
        ch_input_for_gsea.map { r -> r + args + record(tabular: r.input) }
    )
    cls = CUSTOM_TABULARTOGSEACLS(
        ch_input_for_gsea.map { r ->
            r + record(samples: r.samplesheet, separator: args.tabulartogseacls_separator)
        }
    )
    chip = CUSTOM_TABULARTOGSEACHIP(
        ch_input_for_gsea.map { r ->
            record(id: r.id, tabular: r.features_sheet, id_column: r.features_id, symbol: r.features_symbol)
        }
    )

    ch_in_gsea = gct
        .join(cls, by: 'id')
        .join(chip, by: 'id')
        .join(ch_input_for_gsea, by: 'id')

    gsea = GSEA_GSEA(
        ch_in_gsea.map { r -> r + args + record(gene_sets: [r.genesets]) }
    ).join(ch_input_for_gsea, by: 'id')

    decoupler = DECOUPLER_DECOUPLER(
        ch_input_for_other
            .filter { r -> r.method == 'decoupler' }
            .map { r -> r + args + record(mat: r.input, net: r.genesets, annot: r.features_sheet) }
    )

    grea = PROPR_GREA(
        ch_input_for_other
            .filter { r -> r.method == 'grea' }
            .map { r -> r + args + record(adjacency: r.input, gmt: r.genesets) }
    )

    emit:
    gprofiler2: Channel<Gprofiler2Result> = gprofiler2
    gsea: Channel<GseaResult> = gsea.map { r ->
        record(
            id: r.id,
            input_id: r.input_id,
            contrast_id: r.contrast_id,
            variable: r.variable,
            reference: r.reference,
            target: r.target,
            report_tsv_ref: r.report_tsvs_ref,
            report_tsv_target: r.report_tsvs_target,
            report_html_ref: r.report_htmls_ref,
            report_html_target: r.report_htmls_target,
            index_html: r.index_html,
            heat_map_corr_plot: r.heat_map_corr_plot,
            ranked_gene_list: r.ranked_gene_list,
            gene_set_sizes: r.gene_set_sizes,
            histogram: r.histogram,
            heatmap: r.heatmap,
            pvalues_vs_nes_plot: r.pvalues_vs_nes_plot,
            ranked_list_corr: r.ranked_list_corr,
            butterfly_plot: r.butterfly_plot,
            gene_set_tsv: r.gene_set_tsv,
            gene_set_html: r.gene_set_html,
            gene_set_heatmap: r.gene_set_heatmap,
            gene_set_enplot: r.gene_set_enplot,
            gene_set_dist: r.gene_set_dist,
            snapshot: r.snapshot,
            archive: r.archive,
            rpt: r.rpt,
        )
    }
    decoupler: Channel<DecouplerResult> = decoupler
    grea: Channel<GreaResult> = grea.map { r -> record(id: r.id, results: r.results) }
}

record EnrichmentInput {
    id: String
    input: Path
    genesets: Path?   // optional depending on the method
    background: Path? // optional depending on the method
    method: String
}

// Parallel lists, one entry per contrast
record ContrastSet {
    id: String
    contrasts: List<ContrastMeta>
    variable: List<String>
    reference: List<String>
    target: List<String>
    formula: List<String>
    comparison: List<String>
}

record ContrastMeta {
    id: String
}

record SampleSheet {
    id: String
    samplesheet: Path
}

record FeatureSheet {
    id: String
    features_sheet: Path
    features_id: String
    features_symbol: String
}

record EnrichmentArgs {
    gprofiler2_gost_args: String?
    custom_tabulartogseagct_args: Map<String, String>?
    tabulartogseacls_separator: String?
    gsea_gsea_args: String?
    decoupler_decoupler_args: String?
    propr_grea_args: String?
}

record Gprofiler2Result {
    id: String
    all_enrich: Path
    rds: Path?
    plot_png: Path?
    plot_html: Path?
    sub_enrich: Set<Path>
    sub_plot: Set<Path>
    filtered_gmt: Path?
    session_info: Path
}

record GseaResult {
    id: String
    input_id: String
    contrast_id: String
    variable: String
    reference: String
    target: String
    report_tsv_ref: Path
    report_tsv_target: Path
    report_html_ref: Path
    report_html_target: Path
    index_html: Path
    heat_map_corr_plot: Path
    ranked_gene_list: Path
    gene_set_sizes: Path
    histogram: Path
    heatmap: Path
    pvalues_vs_nes_plot: Path
    ranked_list_corr: Path
    butterfly_plot: Path?
    gene_set_tsv: Set<Path>
    gene_set_html: Set<Path>
    gene_set_heatmap: Set<Path>
    gene_set_enplot: Set<Path>
    gene_set_dist: Set<Path>
    snapshot: Set<Path>
    archive: Path?
    rpt: Path
}

record DecouplerResult {
    id: String
    dc_estimate: Set<Path>
    dc_pvals: Set<Path>
    png: Set<Path>
}

record GreaResult {
    id: String
    results: Path
}
