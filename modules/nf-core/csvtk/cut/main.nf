// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CSVTK_CUT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/91/917edb71b915f07fa2838c20e3c731181d3d315cbf8a9bfead41412d2b4ae062/data' :
        'community.wave.seqera.io/library/csvtk:0.37.0--113625988dd3285d' }"

    input:
    tuple val(meta), path(csv, name: 'input/*')
    val in_format
    val out_format
    val fields

    output:
    tuple val(meta), path("${prefix}.${out_extension}"), emit: table
    tuple val("${task.process}"), val('csvtk'), eval("csvtk version | sed -e 's/csvtk v//g'"), emit: versions_csvtk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args   ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def delimiter = in_format == "tsv" ? "\t" : (in_format == "csv" ? "," : in_format)
    def out_delimiter = out_format == "tsv" ? "\t" : (out_format == "csv" ? "," : out_format)
    def quoted_fields = fields.replace("'", "'\\''")
    def quoted_delimiter = delimiter.replace("'", "'\\''")
    def quoted_out_delimiter = out_delimiter.replace("'", "'\\''")
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    csvtk \\
        cut \\
        --fields='${quoted_fields}' \\
        $args \\
        --num-cpus $task.cpus \\
        --delimiter '${quoted_delimiter}' \\
        --out-delimiter '${quoted_out_delimiter}' \\
        --out-file "${prefix}.${out_extension}" \\
        "$csv"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    out_extension = out_format == "tsv" ? 'tsv' : 'csv'
    """
    touch "${prefix}.${out_extension}"
    """
}
