// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process DAMAGEPROFILERRS_LEGACY {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/76/76ffc037c1ad481d3fc6711de206e88b68e785445d8f862b0e531aaa998a4710/data'
        : 'community.wave.seqera.io/library/damageprofiler-rs:1.0.0--92e8e4a7af14b3e5'}"

    input:
    tuple val(meta), path(bam)
    path fasta
    path fai
    path specieslist

    output:
    tuple val(meta), path("${prefix}"), emit: results
    tuple val("${task.process}"), val('damageprofiler-rs'), eval("damageprofiler-rs --version | sed 's/^damageprofiler-rs //'"), topic: versions, emit: versions_damageprofilerrs

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reference = fasta ? "-r ${fasta}" : ''
    def species_list = specieslist ? "-sf ${specieslist}" : ''
    """
    damageprofiler-rs legacy \\
        -i ${bam} \\
        -o ${prefix}/ \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${species_list} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    mkdir -p ${prefix}
    touch ${prefix}/3p_freq_misincorporations.txt
    touch ${prefix}/3pGtoA_freq.txt
    touch ${prefix}/5pCtoT_freq.txt
    touch ${prefix}/5p_freq_misincorporations.txt
    touch ${prefix}/DNA_comp_genome.txt
    touch ${prefix}/DNA_composition_sample.txt
    touch ${prefix}/DamagePlot.pdf
    touch ${prefix}/DamagePlot_five_prime.svg
    touch ${prefix}/DamagePlot_three_prime.svg
    touch ${prefix}/Length_plot.pdf
    touch ${prefix}/Length_plot_combined_data.svg
    touch ${prefix}/Length_plot_forward_reverse_separated.svg
    touch ${prefix}/dmgprof.json
    touch ${prefix}/editDistance.txt
    touch ${prefix}/edit_distance.pdf
    touch ${prefix}/edit_distance.svg
    touch ${prefix}/lgdistribution.txt
    touch ${prefix}/misincorporation.txt
    """
}
