// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PRIDEPY_DOWNLOADFILE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/12/12a040d7ea87b8131e31ce926b34cdfcbb0078d3f645ae6d1581ed3e1942901b/data'
        : 'community.wave.seqera.io/library/pridepy:0.0.16--561de450e6cb976f'}"

    input:
    tuple val(meta), val(file_name), val(pride_accession)

    output:
    tuple val(meta), path("${file_name}"), emit: file
    tuple val("${task.process}"), val('pridepy'), eval('python -c "from importlib.metadata import version; print(version(\'pridepy\'))"'), topic: versions, emit: versions_pridepy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    pridepy download-file-by-name \\
        -a "${pride_accession}" \\
        -f "${file_name}" \\
        -o . \\
        ${args}

    # pridepy exits 0 even when the download fails, so fail explicitly on an empty file
    [ -s "${file_name}" ] || { echo "ERROR: Downloaded file ${file_name} is empty" >&2; exit 1; }
    """

    stub:
    """
    touch "${file_name}"
    """
}
