// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUSIONREPORT_DETECT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        arriba_fusions: Path?,
        starfusion_fusions: Path?,
        fusioncatcher_fusions: Path?,
        fusionreport_ref: Path,
        tools_cutoff: String,
        fusionreport_detect_args: String?,
        fusionreport_detect_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fusion_list: file("*fusionreport.tsv"),
        fusion_list_filtered: file("*fusionreport_filtered.tsv"),
        report: file("*index.html"),
        html: files("*_*.html", optional: true),
        csv: file("*.csv", optional: true),
        json: file("*.json", optional: true),
    )

    script:
    def args = fusionreport_detect_args ?: ''
    def args2 = fusionreport_detect_args2 ?: ''
    def tools = arriba_fusions ? "--arriba ${arriba_fusions} " : ''
    tools += starfusion_fusions ? "--starfusion ${starfusion_fusions} " : ''
    tools += fusioncatcher_fusions ? "--fusioncatcher ${fusioncatcher_fusions} " : ''
    def prefix = output_prefix ?: id
    """
    fusion_report run ${prefix} . \\
        ${fusionreport_ref} ${tools} \\
        --allow-multiple-gene-symbols \\
        --tool-cutoff ${tools_cutoff} \\
        ${args} ${args2}

    mv fusion_list.tsv ${prefix}.fusionreport.tsv
    mv fusion_list_filtered.tsv ${prefix}.fusionreport_filtered.tsv
    mv index.html ${prefix}_fusionreport_index.html
    [ ! -f fusions.csv ] || mv fusions.csv ${prefix}.fusions.csv
    [ ! -f fusions.json ] || mv fusions.json ${prefix}.fusions.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fusionreport_filtered.tsv
    touch ${prefix}.fusionreport.tsv
    touch ${prefix}_fusionreport_index.html
    touch AAA_BBB.html
    touch ${prefix}.fusions.csv
    touch ${prefix}.fusions.json
    """
}
