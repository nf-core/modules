// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process GSEA_GSEA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    // Optional identifier mapping file
    record(
        id: String,
        gct: Path,
        cls: Path,
        gene_sets: List<Path>,
        chip: Path?,
        reference: String,
        target: String,
        gsea_gsea_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rpt: file("*.rpt"),
        index_html: file("*index.html"),
        heat_map_corr_plot: file("*heat_map_corr_plot.html"),
        report_tsvs_ref: file("*gsea_report_for_${reference}.tsv"),
        report_htmls_ref: file("*gsea_report_for_${reference}.html"),
        report_tsvs_target: file("*gsea_report_for_${target}.tsv"),
        report_htmls_target: file("*gsea_report_for_${target}.html"),
        ranked_gene_list: file("*ranked_gene_list*.tsv"),
        gene_set_sizes: file("*gene_set_sizes.tsv"),
        histogram: file("*global_es_histogram.png"),
        heatmap: file("*heat_map_1.png"),
        pvalues_vs_nes_plot: file("*pvalues_vs_nes_plot.png"),
        ranked_list_corr: file("*ranked_list_corr_2.png"),
        butterfly_plot: file("*butterfly_plot.png", optional: true),
        gene_set_tsv: files("gene_sets_*.tsv", optional: true),
        gene_set_html: files("gene_sets_*.html", optional: true),
        gene_set_heatmap: files("gene_sets_*.png", optional: true),
        snapshot: files("*_snapshot*.html", optional: true),
        gene_set_enplot: files("*enplot*.png", optional: true),
        gene_set_dist: files("*gset_rnd_es_dist*.png", optional: true),
        archive: file("*.zip", optional: true),
    )

    script:
    def args = gsea_gsea_args ?: ''
    def prefix = output_prefix ?: id
    def rpt_label = prefix.replaceAll('\\.$', '')
    def chip_command = chip ? "-chip \"${chip}\" -collapse true" : ''
    // gsea-cli takes a comma-delimited -gmx value to pool multiple gene set files into one run.
    def gmx = gene_sets.join(',')

    """
    # Run GSEA

    gsea-cli GSEA \\
        -res "${gct}" \\
        -cls "${cls}#${target}_versus_${reference}" \\
        -gmx "${gmx}" \\
        ${chip_command} \\
        -out . \\
        --rpt_label "${rpt_label}" \\
        ${args}

    # Un-timestamp the outputs for path consistency
    mv "${rpt_label}".Gsea.*/* .
    timestamp=\$(cat *.rpt | grep producer_timestamp | awk '{print \$2}')

    for pattern in _\${timestamp} .\${timestamp}; do
        find . -name "*\${pattern}*" | sed "s|^\\./||" | while read -r f; do
            mv "\$f" "\${f//\$pattern/}"
        done
    done
    sed -i.bak "s/[_\\.]\$timestamp//g" *.rpt *.html && rm *.bak

    # Prefix files that currently lack it
    ls -p | grep -v / | grep -v "${prefix}" | while read -r f; do
        mv \$f ${prefix}\${f}
        sed -i.bak "s/\$f/${prefix}\${f}/g" *.rpt *.html && rm *.bak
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
    tsv_exclude="gene_set_size|gsea_report|ranked_gene_list"

    # Pattern and exclusion for .html files
    html_pattern="*.html"
    html_exclude="gsea_report|heat_map_corr_plot|index|pos_snapshot|neg_snapshot"

    # Pattern and exclusion for .png files
    png_pattern="*.png"
    png_exclude="butterfly|enplot|global_es_histogram|gset_rnd_es_dist|heat_map|pvalues_vs_nes_plot|ranked_list_corr"

    # Rename .tsv files
    rename_files "\$tsv_pattern" "\$tsv_exclude" ".tsv"

    # Rename .html files
    rename_files "\$html_pattern" "\$html_exclude" ".html"

    # Rename .png files
    rename_files "\$png_pattern" "\$png_exclude" ".png"
    """

    stub:
    def prefix = output_prefix ?: id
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
