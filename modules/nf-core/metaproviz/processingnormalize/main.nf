process METAPROVIZ_PROCESSINGNORMALIZE {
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
    tuple val(meta), path("*.normalized.rds")                 , optional: true, emit: se
    tuple val(meta), path("*.normalized.*_matrix.{tsv,csv}")  , optional: true, emit: normalized_matrices
    tuple val(meta), path("*.removed_samples.tsv")            , emit: removed_samples
    tuple val(meta), path("*.missing_values.tsv")             , emit: missing_values
    tuple val(meta), path("*.plots.rds")                      , emit: plots
    tuple val(meta), path("*.report.html")                    , emit: report
    tuple val(meta), path("*.log")                            , emit: log
    tuple val("${task.process}"), val('metaproviz'), val('5.1.0'), emit: versions_metaproviz, topic: versions
    tuple val("${task.process}"), val('r-base'), val('4.5.3'), emit: versions_r_base, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'metaproviz_processingnormalize.R'

    stub:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.normalized.rds \\
          ${prefix}.normalized.{data_matrix,feature_matrix,sample_matrix}.tsv \\
          ${prefix}.removed_samples.tsv ${prefix}.missing_values.tsv \\
          ${prefix}.plots.rds ${prefix}.report.html ${prefix}.log
    """
}
