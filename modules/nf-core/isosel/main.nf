process ISOSEL {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9820bc6f1d438b7d26db8059963952c6bb50cd6c0d6b7af2ff98bb3c1accc1a/data'
        : 'community.wave.seqera.io/library/isosel:2.0--8aa6b042556dbd72'}"

    input:
    tuple val(meta), path(fasta), path(isoforms)

    output:
    tuple val(meta), path("*.aln")              , emit: aln
    tuple val(meta), path("*.scores")           , emit: scores          , optional: true
    tuple val(meta), path("*.log")              , emit: log
    tuple val(meta), path("*_filtered.fasta")   , emit: filtered_fasta  , optional: true
    tuple val(meta), path("*.DistancesScores")  , emit: distance_scores , optional: true
    tuple val("${task.process}"), val('isosel'), eval("isosel -h | sed -n 's/^IsoSel version //p'"), topic: versions, emit: versions_isosel

    when:
    task.ext.when == null || task.ext.when

    script:
    def args          = task.ext.args ?: ''
    def prefix        = task.ext.prefix ?: "${meta.id}"
    def isoforms_file = isoforms ? "--isoforms_file ${isoforms}" : ''
    if ("${fasta}" == "${prefix}.aln") {
        error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    }
    """
    isosel \\
        ${fasta} \\
        ${isoforms_file} \\
        --output_name ${prefix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("${fasta}" == "${prefix}.aln") {
        error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    }
    def distance_mode = args.tokenize().any { arg -> arg in ['-d', '--distance_scores', '-r', '--all_transcripts'] }
    """
    echo ${args}

    touch ${prefix}.aln
    touch ${prefix}.log
    ${isoforms ? "touch ${prefix}_filtered.fasta" : ''}
    ${distance_mode ? "touch ${prefix}.DistancesScores" : "touch ${prefix}.scores"}
    """
}
