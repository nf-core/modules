// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process TREERECS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a6/a6802caa2b27f79f1ac863b7509a4e73fe135b7013199a66935daaef93349487/data'
        : 'community.wave.seqera.io/library/treerecs:1.2--c0148f14a2059312'}"

    input:
    tuple val(meta), path(genetree), path(speciestree)

    output:
    tuple val(meta), path("*.xml"), emit: rectree
    tuple val(meta), path("*.nhx"), emit: nhx, optional: true
    tuple val("${task.process}"), val('treerecs'), eval("treerecs --version | tail -n 1 | cut -d ' ' -f 2"), topic: versions, emit: versions_treerecs

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Use -f: Treerecs reads the long --force as taking a value, so "--force --parallelize" never enabled parallelisation.
    // --parallelize starts one OpenMP thread per processor and ignores OMP_NUM_THREADS: OMP_THREAD_LIMIT caps it at task.cpus.
    """
    export OMP_THREAD_LIMIT=${task.cpus}

    treerecs \\
        $args \\
        --genetree $genetree \\
        --speciestree $speciestree \\
        --outdir treerecs_tmp \\
        --output-format recphyloxml \\
        -f \\
        --parallelize

    mv treerecs_tmp/*.xml ${prefix}.recphylo.xml
    # NHX (newick with duplication tags), written when ext.args adds "-O nhx"
    if ls treerecs_tmp/*.nhx > /dev/null 2>&1; then
        mv treerecs_tmp/*.nhx ${prefix}.nhx
    fi
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args

    touch ${prefix}.recphylo.xml
    ${args.contains('nhx') ? "touch ${prefix}.nhx" : ''}
    """
}
