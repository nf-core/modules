// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CAT_CAT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37fa0d511d804aea4e36af26ee1c489c87829915ec8b845b4f3d740b7ba03514/data'
        : 'community.wave.seqera.io/library/pigz:2.8--ec18efbe4c73520c'}"

    input:
    tuple val(meta), path(files_in)

    output:
    tuple val(meta), path("${prefix}"), emit: file_out
    tuple val("${task.process}"), val("pigz"), eval("pigz --version 2>&1 | sed 's/pigz //g'"),  topic: versions, emit: versions_cat

    when:
    task.ext.when == null || task.ext.when

    script:
    def deprecation_message = """
    WARNING: This module has been deprecated. Please use nf-core/modules/find/concatenate

    Reason:
    This module passes all input files as shell arguments, which can exceed the UNIX ARG_MAX
    limit when concatenating large numbers of files. The find/concatenate module resolves this
    by staging files into a directory and enumerating them with `find`, and also enforces
    consistent input compression (all gzipped or all uncompressed). Also enables faster, parallel
    decompression with pigz.
    """
    assert false: deprecation_message

    def file_list = files_in.collect { file -> file.toString() }
    prefix   = task.ext.prefix ?: "${meta.id}${getFileSuffix(file_list[0])}"
}

// for .gz files also include the second to last extension if it is present. E.g., .fasta.gz
def getFileSuffix(filename) {
    def match = filename =~ /^.*?((\.\w{1,5})?(\.\w{1,5}\.gz$))/
    return match ? match[0][1] : filename.substring(filename.lastIndexOf('.'))
}
