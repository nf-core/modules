process BULLSEYE_SUMMARIZESITES {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/1d/1d1b3ef00779596d2255fc5dffeae072301ccc37d6cdb941c2aa8d67534ced41/data'
        : 'community.wave.seqera.io/library/bullseye:1.1.0--6a0a52edc73ac840'}"

    input:
    tuple val(meta), path(bed_files, stageAs: 'repOnly??/*')
    val min_replicates
    val min_mut
    val edit_fold_threshold

    output:
    tuple val(meta), path("*.bed"), emit: bed
    tuple val("${task.process}"), val('bullseye'), eval("grep -m1 -i 'version' \$(command -v summarize_sites.pl) | grep -oE '[0-9]+\\.[0-9]+(\\.[0-9]+)?'"), topic: versions, emit: versions_bullseye

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.bullseye.sites"
    """
    perl -S summarize_sites.pl \\
        --MinRep ${min_replicates} \\
        --mut ${min_mut} \\
        --fold ${edit_fold_threshold} \\
        --repOnly \\
        $args \\
        ${bed_files} > ${prefix}.bed
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.bullseye.sites"
    """
    touch ${prefix}.bed
    """
}
