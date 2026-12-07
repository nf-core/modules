// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FASTQC {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/81/816bda6dd014e810753f642611232443ddeabb2b47f9681ad43f9044816f00ff/data'
        : 'community.wave.seqera.io/library/fastqc:0.13.0--b342db7b694c9af4' }"

    input:
    tuple val(meta), path(reads, stageAs: '?/*')

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip"), emit: zip
    tuple val("${task.process}"), val('fastqc'), eval('fastqc --version | sed "/FastQC v/!d; s/.*v//"'), emit: versions_fastqc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Make list of old name and new name pairs to use for renaming in the bash while loop
    def old_new_pairs = reads instanceof Path || reads.size() == 1 ? [[reads, "${prefix}.${reads.extension}"]] : reads.withIndex().collect { entry, index -> [entry, "${prefix}_${index + 1}.${entry.extension}"] }
    def rename_to = old_new_pairs*.join(' ').join(' ')
    def renamed_files = old_new_pairs.collect { _old_name, new_name -> new_name }.join(' ')

    // FastQC 0.13 sets the heap to --memory times the files it processes at once; 0.12 to --memory times --threads
    def nfiles = old_new_pairs.size()
    def files_at_once = nfiles > 1 ? Math.min(nfiles, Math.max(1, task.cpus.intdiv(4))) : 1
    def memory_mb = task.memory ? task.memory.toUnit('MB') : null
    // 0.13: a heap of at least half the request, and the whole request at 1 cpu; FastQC accepts 100-25600 MB
    def memory_v013 = memory_mb ? Math.min([memory_mb.intdiv(task.cpus), memory_mb.intdiv(2 * files_at_once), 100].max(), 25600) : null
    // 0.12: the whole request; FastQC accepts 100-10000 MB
    def memory_v012 = memory_mb ? Math.min([memory_mb.intdiv(task.cpus), 100].max(), 10000) : null
    def memory_select = memory_mb
        ? """
    fastqc_memory=${memory_v013}
    case "\$(fastqc --version 2>/dev/null)" in
        *"FastQC v0.12."*) fastqc_memory=${memory_v012} ;;
    esac
    """
        : ''
    def fastqc_memory_arg = memory_mb ? '--memory "$fastqc_memory"' : ''

    """
    printf "%s %s\\n" ${rename_to} | while read old_name new_name; do
        [ -f "\${new_name}" ] || ln -s \$old_name \$new_name
    done
    ${memory_select}
    fastqc \\
        ${args} \\
        --threads ${task.cpus} \\
        ${fastqc_memory_arg} \\
        ${renamed_files}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.html
    touch ${prefix}.zip
    """
}
