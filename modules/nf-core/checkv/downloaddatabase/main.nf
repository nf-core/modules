// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CHECKV_DOWNLOADDATABASE {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b1/b1057f8316efeb196b916f7985343d8cc9f7bad63811e835f210ab1696710164/data'
        : 'community.wave.seqera.io/library/checkv:1.1.1--e929a3594387513e'}"

    output:
    path "${prefix}/*", emit: checkv_db
    tuple val("${task.process}"), val("checkv"), eval("checkv -h 2>&1 | sed '1!d;s/^.*CheckV v//;s/:.*//'"), topic: versions, emit: versions_checkv

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "checkv_db"

    """
    checkv download_database \\
        $args \\
        ./$prefix/
    """

    stub:
    prefix = task.ext.prefix ?: "checkv_db"

    """
    mkdir ${prefix}
    touch ${prefix}/README.txt
    mkdir ${prefix}/genome_db
    touch ${prefix}/genome_db/changelog.tsv
    touch ${prefix}/genome_db/checkv_error.tsv
    touch ${prefix}/genome_db/checkv_info.tsv
    touch ${prefix}/genome_db/checkv_reps.faa
    touch ${prefix}/genome_db/checkv_reps.fna
    touch ${prefix}/genome_db/checkv_reps.tsv
    mkdir ${prefix}/hmm_db
    touch ${prefix}/hmm_db/checkv_hmms.tsv
    touch ${prefix}/hmm_db/genome_lengths.tsv
    """

}
