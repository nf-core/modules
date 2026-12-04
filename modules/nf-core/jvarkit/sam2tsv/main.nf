// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process JVARKIT_SAM2TSV {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bc/bc680f1c3ec3051c693a28d27c11ad3ead8d35baa39395b33f373146b97d6217/data'
        : 'community.wave.seqera.io/library/jvarkit:2024.08.25--42b6bcbac33e667f'}"

    input:
    tuple val(meta), path(bam), path(bai), path(regions_file)
    tuple val(meta2), path(fasta), path(fasta_index), path(fasta_dict)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('jvarkit'), eval("jvarkit -v"), emit: versions_jvarkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def regions_opt = regions_file ? " --regions" + " '${regions_file}' " : ""

    """
    mkdir -p TMP

    jvarkit -Xmx1g -XX:-UsePerfData -Djava.io.tmpdir=TMP sam2tsv \\
        --reference "${fasta}" \\
        --output "${prefix}.tsv" \\
        ${args} \\
        ${regions_opt} \\
        "${bam}"
    rm -rf TMP
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.tsv"
    """
}
