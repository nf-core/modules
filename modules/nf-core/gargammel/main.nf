// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GARGAMMEL {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e5/e55418bd375178eeaf56ea55197b6091a97bada2c256d3b88b0848e5cb2028a5/data'
        : 'community.wave.seqera.io/library/gargammel:1.3.1--adbe366d658c122c'}"

    input:
    tuple val(meta) , path(endo_fasta, stageAs: 'gargammel_input/endo/*'), path(endo_fai, stageAs: 'gargammel_input/endo/*')
    tuple val(meta2), path(bact_fasta, stageAs: 'gargammel_input/bact/*'), path(bact_fai, stageAs: 'gargammel_input/bact/*'), path(bact_list, stageAs: 'gargammel_input/bact/list')
    tuple val(meta3), path(cont_fasta, stageAs: 'gargammel_input/cont/*'), path(cont_fai, stageAs: 'gargammel_input/cont/*')

    output:
    tuple val(meta), path("${prefix}_s{1,2}.fq.gz"), emit: reads_paired, optional: true
    tuple val(meta), path("${prefix}_s.fq.gz")     , emit: reads_single, optional: true
    tuple val(meta), path("${prefix}_d.fa.gz")     , emit: fragments
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    tuple val("${task.process}"), val('gargammel'), val('1.3.1'), emit: versions_gargammel, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    prefix     = task.ext.prefix ?: "${meta.id}"
    def single = meta.single_end ? '-se' : ''
    // With stageAs, Path.name includes the staging directory
    def bact_names = bact_fasta ? [bact_fasta].flatten().collect { fasta -> fasta.name.tokenize('/').last() } : []
    if (bact_names.any { name -> name =~ /\s/ }) {
        error("GARGAMMEL: bacterial FASTA file names must not contain whitespace (gargammel's bact/list format): ${bact_names}")
    }
    // gargammel requires bact/list (file name, weight) for bacterial fragments: default to equal weights
    def bact_weight    = bact_names ? (1.0 / bact_names.size()).toPlainString() : ''
    def make_bact_list = bact_names && !bact_list
        ? "printf '%s\\t%s\\n' " + bact_names.collect { name -> "'" + name.replace("'", "'\\''") + "' ${bact_weight}" }.join(' ') + " > gargammel_input/bact/list"
        : ''
    """
    mkdir -p gargammel_input/endo gargammel_input/bact gargammel_input/cont
    ${make_bact_list}

    gargammel \\
        ${args} \\
        ${single} \\
        --threads ${task.cpus} \\
        -o ${prefix} \\
        gargammel_input
    """

    stub:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    echo "" | gzip > ${prefix}_d.fa.gz
    if [ "${meta.single_end ? 'true' : 'false'}" == "true" ]; then
        echo "" | gzip > ${prefix}_s.fq.gz
    else
        echo "" | gzip > ${prefix}_s1.fq.gz
        echo "" | gzip > ${prefix}_s2.fq.gz
    fi
    """
}
