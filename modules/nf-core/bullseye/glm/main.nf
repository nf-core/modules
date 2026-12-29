process BULLSEYE_GLM {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9b/9b90929d6833262434c14eba487b661f9935e69a9d042ab4606626e4b33c05d9/data'
        : 'community.wave.seqera.io/library/r-bullseyer_r-data.table_r-nfcore.utils:9ffd4135c7f94fe4'}"

    input:
    tuple val(meta), path(coverage), path(mutations), path(samplesheet)

    output:
    tuple val(meta), path("*.glm.tsv")            , emit: results
    tuple val(meta), path("*.R_sessionInfo.log")  , emit: session_info
    path "versions.yml"                         , emit: versions_bullseye_glm, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    args   = task.ext.args   ?: ''
    template 'bullseye_glm.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.glm.tsv
    touch ${prefix}.R_sessionInfo.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e "cat(as.character(getRversion()))")
        r-nfcore.utils: \$(Rscript -e "cat(as.character(packageVersion('nfcore.utils')))")
        r-aod: \$(Rscript -e "cat(as.character(packageVersion('aod')))")
        bullseyer: \$(Rscript -e "cat(as.character(packageVersion('bullseyeR')))")
    END_VERSIONS

    Rscript -e "nfcore.utils::process_end(
        packages = list('r-aod' = 'aod', 'bullseyer' = 'bullseyeR'),
        task_name = '${task.process}',
        versions_path = 'versions.yml',
        log_path = '${prefix}.R_sessionInfo.log'
    )"
    """
}
