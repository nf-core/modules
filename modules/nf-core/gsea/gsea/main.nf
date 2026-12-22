// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GSEA_GSEA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/68/68d1edf7025724df9e083bbe80d87858b7e9e2eda30e9d4d22d4af40a93a9873/data'
        : 'community.wave.seqera.io/library/gsea:4.3.2--6b708f8fa793a714'}"

    input:
    tuple val(meta), path(gct), path(cls), path(gene_sets)
    tuple val(reference), val(target)
    tuple val(meta2), path(chip) // Optional identifier mapping file

    output:
    tuple val(meta), path("*.rpt")                             , emit: rpt
    tuple val(meta), path("*index.html")                       , emit: index_html
    tuple val(meta), path("*heat_map_corr_plot.html")          , emit: heat_map_corr_plot
    tuple val(meta), path("*gsea_report_for_${reference}.tsv") , emit: report_tsvs_ref
    tuple val(meta), path("*gsea_report_for_${reference}.html"), emit: report_htmls_ref
    tuple val(meta), path("*gsea_report_for_${target}.tsv")    , emit: report_tsvs_target
    tuple val(meta), path("*gsea_report_for_${target}.html")   , emit: report_htmls_target
    tuple val(meta), path("*ranked_gene_list*.tsv")            , emit: ranked_gene_list
    tuple val(meta), path("*gene_set_sizes.tsv")               , emit: gene_set_sizes
    tuple val(meta), path("*global_es_histogram.png")          , emit: histogram
    tuple val(meta), path("*heat_map_1.png")                   , emit: heatmap
    tuple val(meta), path("*pvalues_vs_nes_plot.png")          , emit: pvalues_vs_nes_plot
    tuple val(meta), path("*ranked_list_corr_2.png")           , emit: ranked_list_corr
    tuple val(meta), path("*butterfly_plot.png")               , emit: butterfly_plot  , optional: true
    tuple val(meta), path("gene_sets_*.tsv")                   , emit: gene_set_tsv    , optional: true
    tuple val(meta), path("gene_sets_*.html")                  , emit: gene_set_html   , optional: true
    tuple val(meta), path("gene_sets_*.png")                   , emit: gene_set_heatmap, optional: true
    tuple val(meta), path("*_snapshot*.html")                  , emit: snapshot        , optional: true
    tuple val(meta), path("*enplot*.png")                      , emit: gene_set_enplot , optional: true
    tuple val(meta), path("*gset_rnd_es_dist*.png")            , emit: gene_set_dist   , optional: true
    tuple val(meta), path("*.zip")                             , emit: archive         , optional: true
    tuple val("${task.process}"), val('gsea'), val('4.3.2')    , emit: versions_gsea, topic: versions // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.


    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def rpt_label = prefix.replaceAll('\\.$', '')
    def chip_command = chip ? "-chip \"$chip\" -collapse true" : ''
    // gsea-cli takes a comma-delimited -gmx value to pool multiple gene set files into one run.
    def gmx = gene_sets instanceof List ? gene_sets.join(',') : gene_sets

    """
    # Run GSEA

    gsea-cli GSEA \\
        -res "$gct" \\
        -cls "${cls}#${target}_versus_${reference}" \\
        -gmx "$gmx" \\
        $chip_command \\
        -out . \\
        --rpt_label "$rpt_label" \\
        $args

    # Flatten <label>.Gsea.<timestamp>/ into the work dir: drop the timestamp and add the prefix to every
    # file name, plus gene_sets_ on per-gene-set files so the output globs can tell them from the report.
    shopt -s nullglob extglob
    dir=\$(echo "$rpt_label".Gsea.*); ts=\${dir##*.}
    mvto() { local p=\$1 f n; shift; for f; do n=\${f#"\$dir/"}; mv -- "\$f" "\$p\${n//[_.]\$ts/}"; done; }
    mvto ""                   "\$dir/$rpt_label".* "\$dir"/edb
    mvto "$prefix"            "\$dir"/@(index|heat_map_corr_plot|pos_snapshot|neg_snapshot).html "\$dir"/@(gsea_report_for|ranked_gene_list)_* \\
                              "\$dir"/gene_set_sizes.tsv "\$dir"/*.css "\$dir"/@(enplot|gset_rnd_es_dist)_*.png \\
                              "\$dir"/@(butterfly_plot|global_es_histogram|heat_map_1|pvalues_vs_nes_plot|ranked_list_corr_2).png
    mvto "gene_sets_$prefix"  "\$dir"/*.@(tsv|html|png)
    rmdir "\$dir"
    prefix="$prefix" perl -pi -e "s/[_.]\$ts//g; s{\\b(?:href|src)='\\K([^'/:]+\\.(?:html|tsv|png|css))(?=')}{my \\\$f = qq{\\\$ENV{prefix}\\\$1}; -e qq{gene_sets_\\\$f} ? qq{gene_sets_\\\$f} : \\\$f}ge" *.rpt *.html
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rpt
    touch ${prefix}.index.html
    touch ${prefix}.heat_map_corr_plot.html
    touch ${prefix}.gsea_report_for_${reference}.tsv
    touch ${prefix}.gsea_report_for_${reference}.html
    touch ${prefix}.gsea_report_for_${target}.tsv
    touch ${prefix}.gsea_report_for_${target}.html
    touch ${prefix}.ranked_gene_list*.tsv
    touch ${prefix}.gene_set_sizes.tsv
    touch ${prefix}.global_es_histogram.png
    touch ${prefix}.heat_map_1.png
    touch ${prefix}.pvalues_vs_nes_plot.png
    touch ${prefix}.ranked_list_corr_2.png
    """
}
