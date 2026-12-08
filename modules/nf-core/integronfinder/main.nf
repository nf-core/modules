// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process INTEGRONFINDER {
    tag "$meta.id"
    label 'process_low'

    containerOptions workflow.containerEngine in ['singularity', 'apptainer'] ?
        '--env MPLCONFIGDIR=/tmp/mplconfigdir' :
        '-e MPLCONFIGDIR=/tmp/mplconfigdir'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7df868ce6c70fa00545d3d769c653ce42676c25cfea08464d13f2d2c6046fa6a/data'
        : 'community.wave.seqera.io/library/integron_finder:2.0.5--6ccb957f42a06d24'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*/*.gbk")              , emit: gbk, optional: true
    tuple val(meta), path("*/*.integrons")        , emit: integrons
    tuple val(meta), path("*/*.summary")          , emit: summary
    tuple val(meta), path("*/integron_finder.out"), emit: out
    tuple val("${task.process}"), val('integronfinder'), eval("integron_finder --version 2>&1 | sed -n '/^integron_finder version /{s///;s/ .*//;p;}'"), emit: versions_integronfinder, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args                = task.ext.args ?: ''
    def is_compressed_fasta = fasta.getName().endsWith(".gz") ? true : false
    def fasta_name          = fasta.getName().replace(".gz", "")

    """
    if [ "$is_compressed_fasta" == "true" ]; then
        gzip -c -d $fasta > $fasta_name
    fi

    integron_finder \\
        $args \\
        --cpu $task.cpus \\
        $fasta_name
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def gbk_create = args.contains("--gbk") ? "Results_Integron_Finder_${prefix}/${prefix}.gbk" : ""

    """
    mkdir -p Results_Integron_Finder_${prefix}
    ${gbk_create}
    touch "Results_Integron_Finder_${prefix}/${prefix}.integrons"
    touch "Results_Integron_Finder_${prefix}/${prefix}.summary"
    touch "Results_Integron_Finder_${prefix}/integron_finder.out"
    """
}
