// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process JVARKIT_DICT2BED {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c9/c9e4b0ad19da54bf4de75b95e0ab197686721c2e7cfeeeb489121cdf154d929c/data'
        : 'community.wave.seqera.io/library/jvarkit:2024.08.25--46cbc393296af123'}"

    input:
    tuple val(meta), path(dict_files)

    output:
    tuple val(meta), path("*.bed"), emit: bed
    tuple val("${task.process}"), val('jvarkit'), eval("jvarkit -v"), emit: versions_jvarkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def args2  = task.ext.args2 ?: '' /* give a chance to run a command like '| cut -f1,2,3 |sort | uniq' */
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir TMP

    jvarkit -Xmx${task.memory.giga}g -XX:-UsePerfData -Djava.io.tmpdir=TMP \\
        dict2bed \\
        ${args} ${dict_files} \\
        ${args2} > ${prefix}.bed

    rm -rf TMP
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.bed"
    """
}
