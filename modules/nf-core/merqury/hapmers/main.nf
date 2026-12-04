// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MERQURY_HAPMERS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4b/4bd0784c2e5fce1089c0de2693680b58253df9a06e0499cfa1df8e23ee40c985/data'
        : 'community.wave.seqera.io/library/merqury:1.4.1--a1890d1512dd8943'}"

    input:
    tuple val(meta), path(child_meryl, stageAs: 'child.meryl')
    path(maternal_meryl, stageAs: 'mat.meryl')
    path(paternal_meryl, stageAs: 'pat.meryl')

    output:
    tuple val(meta), path('*_mat.hapmer.meryl')         , emit: mat_hapmer_meryl
    tuple val(meta), path('*_pat.hapmer.meryl')         , emit: pat_hapmer_meryl
    tuple val(meta), path('*_inherited_hapmers.fl.png') , emit: inherited_hapmers_fl_png
    tuple val(meta), path('*_inherited_hapmers.ln.png') , emit: inherited_hapmers_ln_png
    tuple val(meta), path('*_inherited_hapmers.st.png') , emit: inherited_hapmers_st_png
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('merqury'), val('1.3'), emit: versions_merqury, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi

    \$MERQURY/trio/hapmers.sh \\
        mat.meryl \\
        pat.meryl\\
        child.meryl \\
        $args

    mv mat.hapmer.meryl             ${prefix}_mat.hapmer.meryl
    mv pat.hapmer.meryl             ${prefix}_pat.hapmer.meryl
    mv inherited_hapmers.fl.png     ${prefix}_inherited_hapmers.fl.png
    mv inherited_hapmers.ln.png     ${prefix}_inherited_hapmers.ln.png
    mv inherited_hapmers.st.png     ${prefix}_inherited_hapmers.st.png
    """

    stub:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi

    echo \\
    "\$MERQURY/trio/hapmers.sh \\
        mat.meryl \\
        pat.meryl\\
        child.meryl \\
        $args"

    mkdir ${prefix}_mat.hapmer.meryl
    touch ${prefix}_mat.hapmer.meryl/0x000000.merylData
    touch ${prefix}_mat.hapmer.meryl/0x000000.merylIndex
    touch ${prefix}_mat.hapmer.meryl/merylIndex

    mkdir ${prefix}_pat.hapmer.meryl
    touch ${prefix}_pat.hapmer.meryl/0x000000.merylData
    touch ${prefix}_pat.hapmer.meryl/0x000000.merylIndex
    touch ${prefix}_pat.hapmer.meryl/merylIndex

    touch ${prefix}_inherited_hapmers.fl.png
    touch ${prefix}_inherited_hapmers.ln.png
    touch ${prefix}_inherited_hapmers.st.png
    """
}
