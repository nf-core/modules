// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GSEA_PRERANKED {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0f/0f4fe28961396eeeaa98484cb4f2db5c79abfdf117700df132312fe5c41bff81/data':
        'community.wave.seqera.io/library/gsea:4.3.2--a7421d7504fd7c81' }"

    input:
    tuple val(meta), path(rnk), path(gene_sets)
    tuple val(meta2), path(chip) // Optional identifier mapping file

    output:
    tuple val(meta), path("*.rpt")                                , emit: rpt
    tuple val(meta), path("*index.html")                          , emit: index_html
    tuple val(meta), path("*gsea_report_for_na_pos.tsv")          , emit: report_tsvs_pos
    tuple val(meta), path("*gsea_report_for_na_pos.html")         , emit: report_htmls_pos
    tuple val(meta), path("*gsea_report_for_na_neg.tsv")          , emit: report_tsvs_neg
    tuple val(meta), path("*gsea_report_for_na_neg.html")         , emit: report_htmls_neg
    tuple val(meta), path("*ranked_gene_list*.tsv")               , emit: ranked_gene_list
    tuple val(meta), path("*gene_set_sizes.tsv")                  , emit: gene_set_sizes
    tuple val(meta), path("*global_es_histogram.png")             , emit: histogram
    tuple val(meta), path("*pvalues_vs_nes_plot.png")             , emit: pvalues_vs_nes_plot
    tuple val(meta), path("*Symbol_to_probe_set_mapping_details.tsv"), emit: chip_mapping   , optional: true
    tuple val(meta), path("gene_sets_*.tsv")                      , emit: gene_set_tsv      , optional: true
    tuple val(meta), path("gene_sets_*.html")                     , emit: gene_set_html     , optional: true
    tuple val(meta), path("*_snapshot*.html")                     , emit: snapshot          , optional: true
    tuple val(meta), path("*enplot*.png")                         , emit: gene_set_enplot   , optional: true
    tuple val(meta), path("*gset_rnd_es_dist*.png")               , emit: gene_set_dist     , optional: true
    tuple val(meta), path("*.zip")                                , emit: archive           , optional: true
    tuple val("${task.process}"), val('gsea'), val('4.3.2')       , emit: versions_gsea, topic: versions // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def rpt_label = prefix.replaceAll('\\.$', '')
    def chip_command = chip ? "-chip \"$chip\" -collapse Collapse" : ''
    // gsea-cli takes a comma-delimited -gmx value to pool multiple gene set files into one run.
    def gmx = gene_sets instanceof List ? gene_sets.join(',') : gene_sets

    """
    gsea-cli GSEAPreranked \\
        -rnk "$rnk" \\
        -gmx "$gmx" \\
        $chip_command \\
        -out . \\
        --rpt_label "$rpt_label" \\
        $args

    # Un-timestamp the outputs for path consistency
    mv "$rpt_label".GseaPreranked.*/* .
    timestamp=\$(cat *.rpt | grep producer_timestamp | awk '{print \$2}')

    for pattern in _\${timestamp} .\${timestamp}; do
        find . -name "*\${pattern}*" | sed "s|^\\./||" | while read -r f; do
            mv "\$f" "\${f//\$pattern/}"
        done
    done
    sed -i.bak "s/[_\\.]\$timestamp//g" *.rpt *.html && rm *.bak

    # Prefix files that currently lack it
    ls -p | grep -v / | grep -v "$prefix" | while read -r f; do
        mv \$f ${prefix}.\${f}
        sed -i.bak "s/\$f/${prefix}.\${f}/g" *.rpt *.html && rm *.bak
    done

    # Rename files so that they can be properly referenced by the output channels
    # Function to rename files based on the given pattern
    rename_files() {
        local pattern=\$1
        local exclude_patterns=\$2
        local extension=\$3

        # Find files matching the pattern but not matching the exclusion patterns
        find . -type f -name "\$pattern" | while read -r file; do
            # Exclude files based on the provided exclusion patterns
            if ! echo "\$file" | grep -qE "\$exclude_patterns"; then
                # Rename the file by adding the prefix "gene_sets_"
                mv "\$file" "\$(dirname "\$file")/gene_sets_\$(basename "\$file")"
            fi
        done
    }

    # Pattern and exclusion for .tsv files
    tsv_pattern="*.tsv"
    tsv_exclude="gene_set_size|gsea_report|ranked_gene_list|Symbol_to_probe_set"

    # Pattern and exclusion for .html files
    html_pattern="*.html"
    html_exclude="gsea_report|index|pos_snapshot|neg_snapshot"


    # Rename .tsv files
    rename_files "\$tsv_pattern" "\$tsv_exclude" ".tsv"

    # Rename .html files
    rename_files "\$html_pattern" "\$html_exclude" ".html"
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rpt
    touch ${prefix}.index.html
    touch ${prefix}.gsea_report_for_na_pos.tsv
    touch ${prefix}.gsea_report_for_na_pos.html
    touch ${prefix}.gsea_report_for_na_neg.tsv
    touch ${prefix}.gsea_report_for_na_neg.html
    touch ${prefix}.ranked_gene_list_na_pos_versus_na_neg.tsv
    touch ${prefix}.gene_set_sizes.tsv
    touch ${prefix}.global_es_histogram.png
    touch ${prefix}.pvalues_vs_nes_plot.png
    """
}
