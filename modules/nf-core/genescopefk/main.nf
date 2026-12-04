// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GENESCOPEFK {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/5e/5ea555a96d67c49cb5ef0a8797af65eb6e3794a8edc7b4d28e34a42fa1601f76/data'
        : 'community.wave.seqera.io/library/genescopefk:1.0.0--dab93357c4a4c2cb'}"

    input:
    tuple val(meta), path(fastk_histex_histogram)

    output:
    tuple val(meta), path("*_linear_plot.png")            , emit: linear_plot
    tuple val(meta), path("*_log_plot.png")               , emit: log_plot
    tuple val(meta), path("*_model.txt")                  , emit: model
    tuple val(meta), path("*_summary.txt")                , emit: summary
    tuple val(meta), path("*_transformed_linear_plot.png"), emit: transformed_linear_plot
    tuple val(meta), path("*_transformed_log_plot.png")   , emit: transformed_log_plot
    tuple val(meta), path("*_genescopefk.log")            , emit: log
    tuple val(meta), env('KMERCOV')                       , emit: kmer_cov
    tuple val("${task.process}"), val('genescopefk'), val('1.0.0'), emit: versions_genescopefk, topic: versions
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping genescopefk in environment.yml.

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    GeneScopeFK.R \\
        $args \\
        --input $fastk_histex_histogram \\
        --output . \\
        --name_prefix ${prefix} > ${prefix}_genescopefk.log

    printf -v KMERCOV "%.2f" \$( grep "^kmercov" *_model.txt | cut -d" " -f2 )
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}_linear_plot.png"
    touch "${prefix}_log_plot.png"
    touch "${prefix}_model.txt"
    touch "${prefix}_summary.txt"
    touch "${prefix}_transformed_linear_plot.png"
    touch "${prefix}_transformed_log_plot.png"
    touch "${prefix}_genescopefk.log"

    printf -v KMERCOV "%.2f" \$( grep "^kmercov" *_model.txt | cut -d" " -f2 )
    """

}
