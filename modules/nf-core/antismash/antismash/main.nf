// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANTISMASH_ANTISMASH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence_input: Path,
        databases: Path,
        gff: Path?,
        antismash_antismash_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html_accessory_files: files("${prefix}/{css,images,js}"),
        gbk_input: files("${prefix}/*.gbk"),
        json_results: file("${prefix}/*.json"),
        log: file("${prefix}/*.log"),
        zip: file("${prefix}/*.zip"),
        html: file("${prefix}/index.html"),
        json_sideloading: file("${prefix}/regions.js"),
        clusterblast_file: file("${prefix}/clusterblast/*_c*.txt", optional: true),
        knownclusterblast_html: file("${prefix}/knownclusterblast/region*/ctg*.html", optional: true),
        knownclusterblast_dir: file("${prefix}/knownclusterblast", type: 'dir', optional: true),
        knownclusterblast_txt: file("${prefix}/knownclusterblast/*_c*.txt", optional: true),
        svg_files_clusterblast: file("${prefix}/svg/clusterblast*.svg", optional: true),
        svg_files_knownclusterblast: file("${prefix}/svg/knownclusterblast*.svg", optional: true),
        gbk_results: files("${prefix}/*region*.gbk", optional: true),
        clusterblastoutput: file("${prefix}/clusterblastoutput.txt", optional: true),
        knownclusterblastoutput: file("${prefix}/knownclusterblastoutput.txt", optional: true),
    )

    script:
    def args = antismash_antismash_args ?: ''
    prefix = output_prefix ?: id
    def gff_flag = gff ? "--genefinding-gff3 ${gff}" : ""

    """
    ## We specifically do not include on-the-fly annotations (--genefinding-tool none) as
    ## this should be run as a separate module for versioning purposes

    antismash \\
        ${args} \\
        ${gff_flag} \\
        -c ${task.cpus} \\
        --output-dir ${prefix} \\
        --output-basename ${prefix} \\
        --genefinding-tool none \\
        --logfile ${prefix}/${prefix}.log \\
        --databases ${databases} \\
        ${sequence_input}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/css
    mkdir ${prefix}/images
    mkdir ${prefix}/js
    touch ${prefix}/NZ_CP069563.1.region001.gbk
    touch ${prefix}/NZ_CP069563.1.region002.gbk
    touch ${prefix}/css/bacteria.css
    touch ${prefix}/genome.gbk
    touch ${prefix}/genome.json
    touch ${prefix}/genome.zip
    touch ${prefix}/images/about.svg
    touch ${prefix}/index.html
    touch ${prefix}/js/antismash.js
    touch ${prefix}/js/jquery.js
    touch ${prefix}/regions.js
    touch ${prefix}/test.log
    """
}
