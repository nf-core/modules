// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BRACKEN_BUILD {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a6/a6d09b0e5b1b85914e71349ba441a8714124b9d051c00a7a1bf9a5c05b84de24/data'
        : 'community.wave.seqera.io/library/bracken:3.1--6021086a4063653d'}"

    input:
    tuple val(meta), path(k2d, stageAs: "bracken-database/"), path(map, stageAs: "bracken-database/"), path(library, stageAs: "bracken-database/library/added/"), path(taxonomy, stageAs: "bracken-database/taxonomy/"), path(database_kraken, stageAs: "bracken-database/")

    output:
    tuple val(meta), path("bracken-database/", includeInputs: true), emit: db
    tuple val(meta), path("bracken-database/database*", includeInputs: true), path("bracken-database/*k2d", includeInputs: true), path("bracken-database/*map", includeInputs: true), path("bracken-database/library/added/*", includeInputs: true), path("bracken-database/taxonomy/*", includeInputs: true), emit: db_separated
    tuple val("${task.process}"), val("bracken"), eval("bracken -v | cut -f2 -d'v'"), topic: versions, emit: versions_bracken

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // absolute database path: bracken-build links a pre-computed database.kraken.tsv to database.kraken with the path it was given, which dangles when relative
    """
    bracken-build \\
        ${args} \\
        -t ${task.cpus} \\
        -d "\$PWD/bracken-database/"
    """

    stub:
    def args = task.ext.args ?: ''
    def read_lengths = args.findAll(/(?:^|\s)-l\s*(\d+)/) { _match, length -> length }
    def read_length = read_lengths ? read_lengths.last() : '100'
    """
    mkdir -p bracken-database/
    if [ -e "bracken-database/database.kraken.tsv" ] && [ ! -e "bracken-database/database.kraken" ]; then
        ln -s database.kraken.tsv "bracken-database/database.kraken"
    elif [ ! -e "bracken-database/database.kraken" ]; then
        touch "bracken-database/database.kraken"
    fi
    touch "bracken-database/database${read_length}mers.kraken"
    touch "bracken-database/database${read_length}mers.kmer_distrib"
    """
}
