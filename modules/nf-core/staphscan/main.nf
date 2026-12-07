// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process STAPHSCAN {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/09/09288077797e3d2733b6a136d7018de001c06f1d7db03361454581e23dea9272/data'
        : 'community.wave.seqera.io/library/staphscan:0.5.0--d04b6fc076ef4038'}"

    input:
    tuple val(meta), path(fastas)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('staphscan'), eval("staphscan --version | sed 's/staphscan //;'"), emit: versions_staphscan, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    staphscan \\
        $args \\
        -o ${prefix}_outdir \\
        --report ${prefix}_summary.tsv \\
        -i $fastas
    mv ${prefix}_outdir/*.tsv . || true
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_summary.tsv
    """
}
