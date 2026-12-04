// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process HUMANN3_REGROUP {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b4/b45335ff04c62ef343e0fd536bd2b44eaea354a0107a2026b7f629fc5df3d2f2/data'
        : 'community.wave.seqera.io/library/humann_metaphlan_python:28c485cb8553ee70'}"

    input:
    tuple val(meta), path(input)
    val groups
    path utility_db

    output:
    tuple val(meta), path("*_regroup.tsv.gz"), emit: regroup
    tuple val("${task.process}"), val('HUMAnN'),    eval("humann --version 2>&1 | sed 's/humann v//'"),               emit: versions_humann,    topic: versions
    tuple val("${task.process}"), val('MetaPhlAn'), eval("metaphlan --version 2>&1 | sed 's/MetaPhlAn version //'"), emit: versions_metaphlan, topic: versions
    tuple val("${task.process}"), val('Python'),    eval("python --version 2>&1 | sed 's/Python //'"),               emit: versions_python,    topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    if [[ $input == *.gz ]]; then
        gunzip -c $input > input.tsv
    else
        cp $input input.tsv
    fi

    printf '%s\n' \\
        'import os, sys' \\
        'import humann.config as config' \\
        'config.utility_mapping_database = os.environ["HUMANN_UTILITY_DB"]' \\
        'from humann.tools.regroup_table import main' \\
        'sys.exit(main())' \\
        > run_regroup.py

    export HUMANN_UTILITY_DB="${utility_db}"

    python run_regroup.py \\
        --input input.tsv \\
        --output ${prefix}_regroup.tsv \\
        --groups ${groups} \\
        ${args}

    gzip -n ${prefix}_regroup.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_regroup.tsv.gz
    """
}
