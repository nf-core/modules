// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GSEA_PRERANKED {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/68/68d1edf7025724df9e083bbe80d87858b7e9e2eda30e9d4d22d4af40a93a9873/data'
        : 'community.wave.seqera.io/library/gsea:4.3.2--6b708f8fa793a714'}"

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
    def rpt_label = prefix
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

    # Flatten <label>.GseaPreranked.<timestamp>/ into the work dir: drop the timestamp and add the prefix to
    # every file name, plus gene_sets_ on per-gene-set files so the output globs can tell them from the report.
    shopt -s nullglob extglob
    dir=\$(echo "$rpt_label".GseaPreranked.*); ts=\${dir##*.}
    mvto() { local p=\$1 f n; shift; for f; do n=\${f#"\$dir/"}; mv -- "\$f" "\$p\${n//[_.]\$ts/}"; done; }
    mvto ""                     "\$dir/$rpt_label".* "\$dir"/edb
    mvto "${prefix}."           "\$dir"/@(index|pos_snapshot|neg_snapshot).html "\$dir"/@(gsea_report_for|ranked_gene_list)_* \\
                                "\$dir"/@(gene_set_sizes|Symbol_to_probe_set_mapping_details).tsv "\$dir"/*.@(png|css)
    mvto "gene_sets_${prefix}." "\$dir"/*.@(tsv|html)
    rmdir "\$dir"
    prefix="${prefix}." perl -pi -e "s/[_.]\$ts//g; s{\\b(?:href|src)='\\K([^'/:]+\\.(?:html|tsv|png|css))(?=')}{my \\\$f = qq{\\\$ENV{prefix}\\\$1}; -e qq{gene_sets_\\\$f} ? qq{gene_sets_\\\$f} : \\\$f}ge" *.rpt *.html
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
