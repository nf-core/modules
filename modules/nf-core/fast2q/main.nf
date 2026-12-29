// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FAST2Q {

    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8e/8e0e847f2078f0d5a74cf85f44b8427d8864f7e8e385448c077e60a786014ff8/data'
        : 'community.wave.seqera.io/library/fast2q_python:53345cdb37a247a8'}"

    input:
    tuple val(meta), path(fastq)
    tuple val(meta2), path(library)

    output:
    tuple val(meta), path("${prefix}.csv")                           , emit: count_matrix
    tuple val(meta), path("${prefix}_stats.csv")                     , emit: stats
    tuple val(meta), path("${prefix}_read_summary.png")              , emit: read_summary
    tuple val(meta), path("${prefix}_reads_per_feature.png")         , emit: reads_per_feature
    tuple val(meta), path("${prefix}_library_qc.png")                , emit: library_qc
    tuple val(meta), path("${prefix}_sample_correlation.png")        , emit: sample_correlation, optional: true
    tuple val(meta), path("multiqc/*_mqc.json")                      , emit: multiqc
    tuple val("${task.process}"), val('fast2q'), eval('2fast2q -v | sed -n "s/Version: //p"'), emit: versions_fast2q, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args            = task.ext.args ?: ''
    prefix              = task.ext.prefix ?: "${meta.id}"
    def input_file      = (fastq instanceof Path && fastq.exists()) ? "--input ${fastq}" : ''
    def library_file    = (library instanceof Path && library.exists()) ? "--features ${library}" : ''

    """
    export MPLCONFIGDIR=\$PWD
    2fast2q \\
        --output ./ \\
        --name ${prefix} \\
        --cpus ${task.cpus} \\
        --no-progress \\
        $input_file \\
        $library_file \\
        $args

    mv 2FAST2Q_output_*/${prefix}* .
    mv 2FAST2Q_output_*/multiqc .
    """

    stub:
    prefix              = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.csv
    touch ${prefix}_stats.csv
    touch ${prefix}_read_summary.png
    touch ${prefix}_reads_per_feature.png
    touch ${prefix}_library_qc.png
    mkdir multiqc
    touch multiqc/${prefix}_fate_mqc.json
    touch multiqc/${prefix}_general_stats_mqc.json
    touch multiqc/${prefix}_library_mqc.json
    """

}
