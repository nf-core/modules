process CCNV_EXTRACT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d1/d11c077695829b63d3e0f0b6be02599accc4d07c8f27b5b803f81f8fd8d5bd15/data'
        : 'community.wave.seqera.io/library/ccnv:2.0.0--9e93dc0efcf374cb'}"

    input:
    tuple val(meta), path(reads), path(reads_index)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("*.ccnv"), emit: ccnv
    tuple val(meta), path("*.extract_qc.json"), emit: qc_json
    tuple val("${task.process}"), val('ccnv'), eval("ccnv --version 2>&1 | sed 's/ccnv //'"), topic: versions, emit: versions_ccnv

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_arg = fasta ? "--fasta $fasta" : ""

    if (!reads_index) {
        error "CCNV_EXTRACT: Missing reads index file"
    }
    """
    ccnv extract\\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        $fasta_arg \\
        $args \\
        $reads
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo $args

    touch ${prefix}.ccnv
    touch ${prefix}.ccnv.extract_qc.json
    """
}
