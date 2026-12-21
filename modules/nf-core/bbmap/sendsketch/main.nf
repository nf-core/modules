// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_SENDSKETCH {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/5671f8753e132d88fd7f82d421c22cb9665f027d904bdb4ad19711d615d947db/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:5e1b6b53d1deccb4'}"

    input:
    tuple val(meta), path(query)
    val save_sketch

    output:
    tuple val(meta), path("${prefix}.txt")           , emit: hits
    tuple val(meta), path("${prefix}.query.sketch")  , emit: sketch, optional: true
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def query_used = [query].flatten()[0]
    if (save_sketch && "${query_used.name}" == "${prefix}.query.sketch") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    def sketch = save_sketch ? "outsketch=\"${prefix}.query.sketch\"" : ''
    def avail_mem = 3072
    if (!task.memory) {
        log.info '[bbmap sendsketch.sh] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    """
    sendsketch.sh -Xmx${avail_mem}M \\
        in="${query_used.name}" \\
        out="${prefix}.txt" \\
        $sketch \\
        threads=${task.cpus} \\
        $args
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def query_used = [query].flatten()[0]
    if (save_sketch && "${query_used.name}" == "${prefix}.query.sketch") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    def touch_sketch = save_sketch ? "touch \"${prefix}.query.sketch\"" : ''
    """
    echo "$args"

    touch "${prefix}.txt"
    $touch_sketch
    """
}
