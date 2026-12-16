// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MSQUALITY_CALCULATEMETRICS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/98/98da9a5cd31179d2e993fbcee108e04b1c85d97e8c1915f4bd0eca88c6a34562/data'
        : 'community.wave.seqera.io/library/bioconductor-msquality_bioconductor-mzr_bioconductor-spectra_r-rmzqc:cdd8e874a13c2cf3'}"
    input:
    tuple val(meta), path(mzml, arity: '1')
    val metrics

    output:
    tuple val(meta), path("*.mzQC"), emit: mzqc
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def supported_metrics = [
            'numberSpectra',
            'chromatographyDuration',
            'rtAcquisitionRange',
            'mzAcquisitionRange',
            'numberEmptyScans',
            'areaUnderTic',
            'areaUnderTicRtQuantiles',
            'ticQuantileRtFraction',
            'msSignal10xChange',
        ]
    def requested_metrics = metrics == null ? [] : (metrics instanceof Collection ? metrics : [metrics])
    requested_metrics = requested_metrics.collect{metric -> metric.toString().trim()}.findAll()
    def unknown_metrics = requested_metrics - supported_metrics
    if (unknown_metrics){
        error(
            "Unsupported MsQuality metric(s): ${unknown_metrics.join(', ')}. " +
            "Supported metrics are: ${supported_metrics.join(', ')}."
        )
    }
    selected_metrics = (requested_metrics ?: supported_metrics).unique()
    template 'msquality_calculatemetrics.R'

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mzQC
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-msquality: \$(Rscript -e 'cat(as.character(packageVersion("MsQuality")))')
        bioconductor-spectra: \$(Rscript -e 'cat(as.character(packageVersion("Spectra")))')
        bioconductor-mzr: \$(Rscript -e 'cat(as.character(packageVersion("mzR")))')
        r-rmzqc: \$(Rscript -e 'cat(as.character(packageVersion("rmzqc")))')
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
    END_VERSIONS
    """
}
