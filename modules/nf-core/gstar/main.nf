// Copyright (c) the nf-core community under an open-source MIT license.
process GSTAR {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/85/85ed50ac8752a4bfec13e6401ff8ff70adb3608ecf53240353b0eeec4a29ad8c/data'
        : 'community.wave.seqera.io/library/gstar:1.0--8466b559e963fc9a'}"

    input:
    tuple val(meta), path(small_rnas)
    tuple val(meta2), path(transcriptome)

    output:
    tuple val(meta), path("${prefix}.gstar.txt"), emit: alignments
    tuple val(meta), path("${prefix}.gstar.log"), emit: log
    tuple val("${task.process}"), val('gstar'), eval("GSTAr.pl -v 2>&1 | sed 's/GSTAr.pl version //' || true"), topic: versions, emit: versions_gstar
    tuple val("${task.process}"), val('rnaplex'), eval("RNAplex --version | sed 's/RNAplex //'"), topic: versions, emit: versions_rnaplex

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${meta2.id}"
    // GSTAr writes fixed-name temp files to the working directory; one call per task
    // GSTAr needs whitespace-free transcript names and one sequence line per query
    """
    awk '{ sub(/\\r\$/, "") } /^>/ { print \$1; next } { print }' ${transcriptome} > gstar_transcripts.fa
    awk '{ sub(/\\r\$/, "") } /^>/ { if (seq != "") print seq; print; seq = ""; next } NF { seq = seq \$0 } END { if (seq != "") print seq }' ${small_rnas} > gstar_queries.fa

    GSTAr.pl \\
        ${args} \\
        gstar_queries.fa \\
        gstar_transcripts.fa \\
        > ${prefix}.gstar.txt \\
        2> >(tee ${prefix}.gstar.log >&2)
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta2.id}"
    """
    touch ${prefix}.gstar.txt
    touch ${prefix}.gstar.log
    """
}
