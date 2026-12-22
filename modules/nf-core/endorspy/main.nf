// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ENDORSPY {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/31/31a73905605530e3391a60e191716a10bb52e3034bdfff31eae5a48f258a9e19/data'
        : 'community.wave.seqera.io/library/endorspy:1.3--28e5bab5c52ab5a0'}"

    input:
    tuple val(meta), path(stats_raw), path(stats_qualityfiltered), path(stats_deduplicated)

    output:
    tuple val(meta), path("*_mqc.json"), emit: json
    tuple val("${task.process}"), val('endorspy'), eval("endorspy --version 2>&1 | sed 's/^endorS.py //'"), emit: versions_endorspy, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def optionalraw = stats_raw  ? "-r ${stats_raw}" : ''
    def optionalqualityfiltered = stats_qualityfiltered ? "-q ${stats_qualityfiltered}" : ''
    def optionaldeduplicated    = stats_deduplicated    ? "-d ${stats_deduplicated}"    : ''

    if ( stats_qualityfiltered && !stats_raw && !stats_deduplicated ) error "ERROR: only input channel stats_qualityfiltered provided. No stats can be calculated. Add at least one additional input channel: stats_raw or stats_deduplicated"

    """
    endorspy \\
        $optionalraw \\
        $optionalqualityfiltered \\
        $optionaldeduplicated \\
        $args \\
        -o json \\
        -n $prefix
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_mqc.json
    """
}
