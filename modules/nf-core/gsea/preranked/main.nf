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

    # Flatten the timestamped report directory (<label>.GseaPreranked.<timestamp>)
    set -- "$rpt_label".GseaPreranked.*/
    report_dir=\${1%/}
    timestamp=\${report_dir##*.}
    mv "\$report_dir"/* .
    rmdir "\$report_dir"

    # Per file: drop the timestamp, add the prefix, and add gene_sets_ to the per-gene-set
    # tsv/html files so the output globs can tell them apart from the report files.
    # Every renamed file is also rewritten in the .rpt/.html links.
    esc() { printf '%s\\n' "\$1" | sed 's/[][\\.*^\$/&]/\\\\&/g'; }
    rewrite=\$(mktemp)
    echo "s/[_.]\$timestamp//g" > "\$rewrite"
    for f in *; do
        [ -f "\$f" ] || continue
        name=\${f//[_.]\$timestamp/}
        linked="${prefix}.\$name"
        new=\$linked
        case "\$name" in
            "$rpt_label".*) linked=\$name; new=\$name ;;
            gene_set_sizes.tsv|gsea_report_for_*|ranked_gene_list_*) ;;
            Symbol_to_probe_set_mapping_details.tsv) ;;
            index.html|pos_snapshot.html|neg_snapshot.html) ;;
            *.tsv|*.html) new="gene_sets_\$linked" ;;
        esac
        [ "\$new" = "\$f" ] || mv -- "\$f" "\$new"
        [ "\$linked" = "\$name" ] || echo "s/\$(esc "\$name")/\$(esc "${prefix}.")&/g" >> "\$rewrite"
    done
    sed -i -f "\$rewrite" *.rpt *.html
    rm "\$rewrite"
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
