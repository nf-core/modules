process DOTMATCH_CRISPRCOUNT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c6/c63d7567e9841d8bacc3fdc6278879c66c0fd558117f51d2ffaef2501adaf776/data'
        : 'community.wave.seqera.io/library/dotmatch:0.7.0--e35a0dc208e9aea9'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(library)

    output:
    tuple val(meta), path("*.counts.mageck.tsv"), emit: counts
    tuple val(meta), path("*.summary.json"), emit: summary
    tuple val(meta), path("*.sample_qc.tsv"), emit: sample_qc
    tuple val("${task.process}"), val('dotmatch'), eval('dotmatch --version | sed "s/^dotmatch //"'), emit: versions_dotmatch, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample_id\\tfastq\\n' > samples.tsv
    printf '%s\\t%s\\n' '${meta.id}' '${reads}' >> samples.tsv

    dotmatch crispr-count \\
        --library ${library} \\
        --samples samples.tsv \\
        --threads ${task.cpus} \\
        --out ${prefix}.counts.mageck.tsv \\
        --summary ${prefix}.summary.json \\
        --sample-qc ${prefix}.sample_qc.tsv \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.counts.mageck.tsv
    touch ${prefix}.summary.json
    touch ${prefix}.sample_qc.tsv
    """
}
