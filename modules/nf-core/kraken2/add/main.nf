// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process KRAKEN2_ADD {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ec/ec5af88da27c32c52b667af2af67ce76ffc96715c1a40e0f4ab72dd87623adfa/data'
        : 'community.wave.seqera.io/library/kraken2_coreutils_pigz:b111fc3860b64b23'}"

    input:
    tuple val(meta), path(fasta)
    tuple val(meta2), path(taxonomy_names, stageAs: 'taxonomy/names.dmp'), path(taxonomy_nodes, stageAs: 'taxonomy/nodes.dmp'), path(accession2taxid, stageAs: 'taxonomy/*')
    tuple val(meta3), path(seqid2taxid, stageAs: 'seqid2taxid.map')

    output:
    tuple val(meta), path("${prefix}/library/added/*", includeInputs: true), emit: library_added_files
    tuple val(meta), path("${prefix}/seqid2taxid.map", includeInputs: true), optional: true, emit: seqid2taxid_map
    tuple val(meta), path("${prefix}/taxonomy/*", includeInputs: true), emit: taxonomy_files
    tuple val("${task.process}"), val('kraken2'), eval('kraken2 --version 2>&1 | head -1 | sed "s/^.*Kraken version //; s/ .*//"'), topic: versions, emit: versions_kraken2

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_names = (fasta instanceof List ? fasta : [fasta]).collect { fasta_file -> "\"${fasta_file.name}\"" }.join(' ')
    def inject_custom_seqid2taxid_map = seqid2taxid ? "cp \"${seqid2taxid.name}\" \"${prefix}/\"" : ""
    """
    mkdir -p "${prefix}"
    mv "taxonomy" "${prefix}"

    ${inject_custom_seqid2taxid_map}

    for fasta_file in ${fasta_names}; do
        kraken2-build \\
            --add-to-library "\$fasta_file" \\
            --db "${prefix}" \\
            --threads ${task.cpus} \\
            ${args}
    done
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def n_fasta = fasta instanceof List ? fasta.size() : 1
    def touch_masked = args.contains('--no-masking') ? "" : "touch \"${prefix}\"/library/added/stub{1..${n_fasta}}.fna.masked"
    def inject_custom_seqid2taxid_map = seqid2taxid ? "cp \"${seqid2taxid.name}\" \"${prefix}/\"" : ""
    """
    echo "${args}"
    mkdir -p "${prefix}/library/added"
    mv "taxonomy" "${prefix}"

    ${inject_custom_seqid2taxid_map}

    touch "${prefix}"/library/added/prelim_map_stub{1..${n_fasta}}.txt "${prefix}"/library/added/stub{1..${n_fasta}}.fna
    ${touch_masked}
    """
}
