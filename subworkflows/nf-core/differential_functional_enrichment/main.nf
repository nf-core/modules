// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Perform enrichment analysis
//
include { GPROFILER2_GOST          } from '../../../modules/nf-core/gprofiler2/gost/main.nf'
include { CUSTOM_TABULARTOGSEAGCT  } from '../../../modules/nf-core/custom/tabulartogseagct/main.nf'
include { CUSTOM_TABULARTOGSEACLS  } from '../../../modules/nf-core/custom/tabulartogseacls/main.nf'
include { CUSTOM_TABULARTOGSEACHIP } from '../../../modules/nf-core/custom/tabulartogseachip/main.nf'
include { CUSTOM_TABULARTOGSEARNK  } from '../../../modules/nf-core/custom/tabulartogsearnk/main.nf'
include { GSEA_GSEA                } from '../../../modules/nf-core/gsea/gsea/main.nf'
include { GSEA_PRERANKED           } from '../../../modules/nf-core/gsea/preranked/main.nf'
include { PROPR_GREA               } from '../../../modules/nf-core/propr/grea/main.nf'
include { DECOUPLER_DECOUPLER      } from '../../../modules/nf-core/decoupler/decoupler/main'

// Combine meta maps, including merging non-identical values of shared keys (e.g. 'id')
def mergeMaps(meta, meta2){
    (meta + meta2).collectEntries { k, v ->
        meta[k] && meta[k] != v ? [k, "${meta[k]}_${v}"] : [k, v]
    }
}

workflow DIFFERENTIAL_FUNCTIONAL_ENRICHMENT {
    take:
    // input data for functional analysis
    // Note that genesets and background are optional depending on the method.
    // Please set to [] if not provided, eg: [meta, input, [], [], method]
    ch_input                 // [ meta, input file, genesets file, background file, method to run ]

    // other - for the moment these files are only needed for GSEA
    // as it is the only one that takes expression data as input
    // if in the future this setting is changed, this section could be removed
    ch_contrasts             // [ meta, [meta_contrast], [variable], [reference], [target], [formula], [comparison] ]
    ch_samplesheet           // [ meta, samples sheet ]
    ch_featuresheet          // [ meta, features sheet, features id, features symbol ]

    main:
    // Add method information into meta map of ch_input
    // This information is used later to determine which method to run for each input
    // Also, reorganize the structure to match them with the modules' input organization
    ch_input_for_other = ch_input
        .join(ch_featuresheet)
        .multiMap { meta, file, genesets, background, method, features_sheet, features_id, features_symbol ->
            def meta_with_method = meta + [ 'functional_method': method ]
            input:
                [ meta_with_method, file ]
            genesets:
                [ meta_with_method, genesets ]
            background:
                [ meta_with_method, background ]
            features:
                [ meta_with_method, features_sheet, features_id, features_symbol]
        }

    // In the case of GSEA, it needs additional files coming from other channels that other methods don't use
    // here we define the input channel for the GSEA section

    def criteria = multiMapCriteria { meta, input, genesets, _background, method, samplesheet, featuresheet, features_id, features_symbol, meta_contrast, _variable, _reference, _target, _formula, _comparison ->
        def meta_with_method = meta + [ 'functional_method': method ]
        def meta_with_contrast = mergeMaps(meta_contrast, meta_with_method)
        input:
            [ meta_with_contrast, input ]
        genesets:
            [ meta_with_contrast, genesets ]
        contrasts_and_samples:
            [ meta_with_contrast, samplesheet ]
        features:
            [ meta_with_contrast, featuresheet ]
        features_cols:
            [ features_id, features_symbol ]
    }

    // GSEA uses meta.variable, so only keep contrasts where meta.variable is present
    ch_contrasts_transposed = ch_contrasts.transpose()
        .filter { _meta, _contrastMap, variable, _reference, _target, _formula, _comparison ->
            variable?.trim()
        }

    ch_input_for_gsea = ch_input
        .filter{ it -> it[4] == 'gsea' }
        .combine(ch_samplesheet.join(ch_featuresheet), by:0)
        .combine(ch_contrasts_transposed, by:0)
        .multiMap(criteria)

    // Preranked GSEA ranks the features of the differential results by the column
    // named in meta.rank_column; no phenotype or expression data are needed
    ch_input_for_gsea_preranked = ch_input_for_other.input
        .filter{ meta, _file -> meta.functional_method == 'gsea_preranked' }
        .join(ch_input_for_other.genesets)
        .join(ch_input_for_other.features)
        .multiMap { meta, file, genesets, features_sheet, features_id, features_symbol ->
            input:
                [ meta, file ]
            genesets:
                [ meta, genesets ]
            features:
                [ meta, features_sheet ]
            features_cols:
                [ features_id, features_symbol ]
            rnk_cols:
                [ features_id, meta.rank_column ]
        }

    // ----------------------------------------------------
    // Perform enrichment analysis with gprofiler2
    // ----------------------------------------------------

    GPROFILER2_GOST(
        ch_input_for_other.input.filter{ index -> index[0].functional_method == 'gprofiler2' },
        ch_input_for_other.genesets.filter{ index -> index[0].functional_method == 'gprofiler2'},
        ch_input_for_other.background.filter{ index -> index[0].functional_method == 'gprofiler2'}
    )

    // ----------------------------------------------------
    // Perform enrichment analysis with GSEA
    // ----------------------------------------------------

    CUSTOM_TABULARTOGSEAGCT(ch_input_for_gsea.input)
    CUSTOM_TABULARTOGSEACLS(ch_input_for_gsea.contrasts_and_samples)

    // The chip file is shared by GSEA and preranked GSEA, whose metas differ in functional_method
    ch_chip_input = ch_input_for_gsea.features.merge(ch_input_for_gsea.features_cols)
        .mix(ch_input_for_gsea_preranked.features.merge(ch_input_for_gsea_preranked.features_cols))
        .multiMap { meta, features_sheet, features_id, features_symbol ->
            features:
                [ meta, features_sheet ]
            features_cols:
                [ features_id, features_symbol ]
        }
    CUSTOM_TABULARTOGSEACHIP(
        ch_chip_input.features,
        ch_chip_input.features_cols
    )

    ch_in_gsea = CUSTOM_TABULARTOGSEAGCT.out.gct
        .join(CUSTOM_TABULARTOGSEACLS.out.cls)
        .join( ch_input_for_gsea.genesets )
        .join( CUSTOM_TABULARTOGSEACHIP.out.chip )
        .multiMap { meta, gct, cls, genesets, chip ->
            input:
            [meta, gct, cls, genesets]
            ref_target:
            [meta.reference, meta.target]
            chip:
            [meta, chip]
        }

    GSEA_GSEA(
        ch_in_gsea.input,
        ch_in_gsea.ref_target,
        ch_in_gsea.chip
    )

    // ----------------------------------------------------
    // Perform enrichment analysis with preranked GSEA
    // ----------------------------------------------------

    CUSTOM_TABULARTOGSEARNK(
        ch_input_for_gsea_preranked.input,
        ch_input_for_gsea_preranked.rnk_cols
    )

    ch_in_gsea_preranked = CUSTOM_TABULARTOGSEARNK.out.rnk
        .join( ch_input_for_gsea_preranked.genesets )
        .join( CUSTOM_TABULARTOGSEACHIP.out.chip )
        .multiMap { meta, rnk, genesets, chip ->
            input:
            [meta, rnk, genesets]
            chip:
            [meta, chip]
        }

    GSEA_PRERANKED(
        ch_in_gsea_preranked.input,
        ch_in_gsea_preranked.chip
    )

    // ----------------------------------------------------
    // Perform enrichment analysis with DECOUPLER
    // ----------------------------------------------------

    DECOUPLER_DECOUPLER(
        ch_input_for_other.input.filter{ index -> index[0].functional_method == 'decoupler' },
        ch_input_for_other.genesets.filter{ index -> index[0].functional_method == 'decoupler'},
        ch_input_for_other.features.filter{ index -> index[0].functional_method == 'decoupler'}
            .map{ meta, features_sheet, _features_id, _features_symbol -> [meta, features_sheet] }
    )

    // ----------------------------------------------------
    // Perform enrichment analysis with GREA
    // ----------------------------------------------------

    PROPR_GREA(
        ch_input_for_other.input.filter{ index -> index[0].functional_method == 'grea' },
        ch_input_for_other.genesets.filter{ index -> index[0].functional_method == 'grea' }
    )

    // ----------------------------------------------------
    // collect generic outputs
    // ----------------------------------------------------

    ch_session_info = GPROFILER2_GOST.out.session_info

    emit:
    // here we emit the outputs that will be useful afterwards in the
    // nf-core/differentialabundance pipeline

    // gprofiler2-specific outputs
    gprofiler2_plot_html            = GPROFILER2_GOST.out.plot_html
    gprofiler2_all_enrich           = GPROFILER2_GOST.out.all_enrich
    gprofiler2_sub_enrich           = GPROFILER2_GOST.out.sub_enrich
    gprofiler2_artifacts            = GPROFILER2_GOST.out.plot_png
    gprofiler2_sub_plot             = GPROFILER2_GOST.out.sub_plot
    gprofiler2_rds                  = GPROFILER2_GOST.out.rds
    gprofiler2_filtered_gmt         = GPROFILER2_GOST.out.filtered_gmt

    // gsea-specific outputs
    // Preranked results are emitted alongside the phenotype-permutation ones. Positive scores
    // (na_pos) correspond to the target level, negative scores (na_neg) to the reference level.
    gsea_report_tsv                 = GSEA_GSEA.out.report_tsvs_ref.join(GSEA_GSEA.out.report_tsvs_target)
        .mix(GSEA_PRERANKED.out.report_tsvs_neg.join(GSEA_PRERANKED.out.report_tsvs_pos))
    gsea_report_html                = GSEA_GSEA.out.report_htmls_ref.join(GSEA_GSEA.out.report_htmls_target)
        .mix(GSEA_PRERANKED.out.report_htmls_neg.join(GSEA_PRERANKED.out.report_htmls_pos))
    gsea_index_html                 = GSEA_GSEA.out.index_html.mix(GSEA_PRERANKED.out.index_html)
    gsea_heat_map_corr_plot         = GSEA_GSEA.out.heat_map_corr_plot
    gsea_ranked_gene_list           = GSEA_GSEA.out.ranked_gene_list.mix(GSEA_PRERANKED.out.ranked_gene_list)
    gsea_gene_set_sizes             = GSEA_GSEA.out.gene_set_sizes.mix(GSEA_PRERANKED.out.gene_set_sizes)
    gsea_histogram                  = GSEA_GSEA.out.histogram.mix(GSEA_PRERANKED.out.histogram)
    gsea_heatmap                    = GSEA_GSEA.out.heatmap
    gsea_pvalues_vs_nes_plot        = GSEA_GSEA.out.pvalues_vs_nes_plot.mix(GSEA_PRERANKED.out.pvalues_vs_nes_plot)
    gsea_ranked_list_corr           = GSEA_GSEA.out.ranked_list_corr
    gsea_butterfly_plot             = GSEA_GSEA.out.butterfly_plot
    gsea_gene_set_tsv               = GSEA_GSEA.out.gene_set_tsv.mix(GSEA_PRERANKED.out.gene_set_tsv)
    gsea_gene_set_html              = GSEA_GSEA.out.gene_set_html.mix(GSEA_PRERANKED.out.gene_set_html)
    gsea_gene_set_heatmap           = GSEA_GSEA.out.gene_set_heatmap
    gsea_gene_set_enplot            = GSEA_GSEA.out.gene_set_enplot.mix(GSEA_PRERANKED.out.gene_set_enplot)
    gsea_gene_set_dist              = GSEA_GSEA.out.gene_set_dist.mix(GSEA_PRERANKED.out.gene_set_dist)
    gsea_snapshot                   = GSEA_GSEA.out.snapshot.mix(GSEA_PRERANKED.out.snapshot)
    gsea_archive                    = GSEA_GSEA.out.archive.mix(GSEA_PRERANKED.out.archive)
    gsea_rpt                        = GSEA_GSEA.out.rpt.mix(GSEA_PRERANKED.out.rpt)

    // decoupler-specific outputs
    decoupler_dc_estimate           = DECOUPLER_DECOUPLER.out.dc_estimate
    decoupler_dc_pvals              = DECOUPLER_DECOUPLER.out.dc_pvals
    decoupler_png                   = DECOUPLER_DECOUPLER.out.png

    // grea-specific outputs
    grea_results                    = PROPR_GREA.out.results

    // tool versions
    session_info                    = ch_session_info
}
