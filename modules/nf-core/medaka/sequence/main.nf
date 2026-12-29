// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MEDAKA_SEQUENCE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/32/3276fa13527a5818c3a441e2df06b6243de41384e1709470973a787262a9c741/data'
        : 'community.wave.seqera.io/library/medaka:2.3.0--b0a1b5ed4c538c1d'}"

    input:
    tuple val(meta), path(hdf_files, stageAs: '?/*'), path(assembly)

    output:
    tuple val(meta), path("*.medaka.fa.gz"), emit: assembly
    tuple val(meta), path("*.gaps_in_draft_coords.bed"), emit: filled_gaps
    tuple val("${task.process}"), val('medaka'), eval('medaka --version 2>&1 | sed "s/medaka //g"'), topic: versions, emit: versions_medaka

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.medaka"
    def input = hdf_files instanceof List ? hdf_files.join(' ') : hdf_files
    def is_compressed = assembly.getExtension() == "gz" ? true : false
    def assembly_name = is_compressed ? assembly.getBaseName() : assembly.name
    // NOTE: medaka sequence does not respect fasta sequence order
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${assembly} > ${assembly_name}
    fi

    medaka sequence \\
        --threads ${task.cpus} \\
        ${args} \\
        ${input} \\
        ${assembly_name} \\
        ${prefix}.fa

    # bgzip for better downstream compatibility with samtools
    bgzip -@ ${task.cpus} ${prefix}.fa
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.medaka"
    """
    echo "" | gzip > ${prefix}.fa.gz
    touch ${prefix}.fa.gaps_in_draft_coords.bed
    """
}
