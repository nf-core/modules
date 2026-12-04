// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process METAMAPS_CLASSIFY {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/81/815d7afa5ba271bcd8ee21cc6014b12c8a298a57057e53af2a7271e816294d25/data'
        : 'community.wave.seqera.io/library/metamaps:0.1.633d2e0--b224e84c879c37a4'}"

    input:
    tuple val(meta), path(classification_res), path(meta_file), path(meta_unmappedreadsLengths), path(para_file)
    path database_folder


    output:
    tuple val(meta), path("*classification_res.EM.WIMP")                              , emit: wimp
    tuple val(meta), path("*classification_res.EM.evidenceUnknownSpecies")            , emit: evidence_unknown_species
    tuple val(meta), path("*classification_res.EM.reads2Taxon")                       , emit: reads2taxon
    tuple val(meta), path("*classification_res.EM")                                   , emit: em
    tuple val(meta), path("*classification_res.EM.contigCoverage")                    , emit: contig_coverage
    tuple val(meta), path("*classification_res.EM.lengthAndIdentitiesPerMappingUnit") , emit: length_and_id
    tuple val(meta), path("*classification_res.EM.reads2Taxon.krona")                 , emit: krona
    tuple val("${task.process}"), val('metamaps'), eval("metamaps | sed -n 's/.*MetaMaps v //p'"), emit: versions_metamaps, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    metamaps \\
        classify \\
        ${args} \\
        --mappings ${classification_res} \\
        --threads ${task.cpus} \\
        --DB ${database_folder}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_classification_res.EM.WIMP
    touch ${prefix}_classification_res.EM.evidenceUnknownSpecies
    touch ${prefix}_classification_res.EM.reads2Taxon
    touch ${prefix}_classification_res.EM
    touch ${prefix}_classification_res.EM.contigCoverage
    touch ${prefix}_classification_res.EM.lengthAndIdentitiesPerMappingUnit
    touch ${prefix}_classification_res.EM.reads2Taxon.krona
    """

}
