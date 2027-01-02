process METAPROVIZ_PROCESSINGOUTLIERS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bioconductor-metaproviz:5.1.0--r45hdfd78af_0-amd64' :
        'quay.io/biocontainers/bioconductor-metaproviz:5.1.0--r45hdfd78af_0-amd64' }"

    input:
    tuple val(meta), path(se_rds), path(data_matrix), path(feature_matrix), path(sample_matrix)
    val output_format

    output:
    tuple val(meta), path("*.outliers.rds")                   , optional: true, emit: se
    tuple val(meta), path("*.outliers.*_matrix.{tsv,csv}")    , optional: true, emit: outlier_matrices
    tuple val(meta), path("*.outlier_samples.tsv")            , emit: outlier_samples
    tuple val(meta), path("*.zero_variance_features.tsv")     , emit: zero_variance_features
    tuple val(meta), path("*.plots.rds")                      , emit: plots
    tuple val(meta), path("*.report.html")                    , emit: report
    tuple val(meta), path("*.log")                            , emit: log
    tuple val("${task.process}"), val('metaproviz'), val('5.1.0'), emit: versions_metaproviz, topic: versions
    tuple val("${task.process}"), val('r-base'), val('4.5.3'), emit: versions_r_base, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'metaproviz_processingoutliers.R'

    stub:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def format   = (output_format ?: 'se').toLowerCase()
    def data_out = format == 'se' ? "${prefix}.outliers.rds" : "${prefix}.outliers.{data_matrix,feature_matrix,sample_matrix}.${format}"
    """
    touch ${data_out} \\
          ${prefix}.outlier_samples.tsv ${prefix}.zero_variance_features.tsv \\
          ${prefix}.plots.rds ${prefix}.report.html ${prefix}.log
    """
}
