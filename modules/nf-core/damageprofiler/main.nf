// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DAMAGEPROFILER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path?,
        fai: Path?,
        specieslist: Path?,
        damageprofiler_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix, type: 'dir'),
    )

    script:
    def args = damageprofiler_args ?: ''
    prefix = output_prefix ?: id
    def reference = fasta ? "-r ${fasta}" : ""
    def species_list = specieslist ? "-sf ${specieslist}" : ""
    """
    damageprofiler \\
        -i ${bam} \\
        -o ${prefix}/ \\
        ${args} \\
        ${reference} \\
        ${species_list}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}

    touch ${prefix}/3pGtoA_freq.txt
    touch ${prefix}/3p_freq_misincorporations.txt
    touch ${prefix}/5pCtoT_freq.txt
    touch ${prefix}/5p_freq_misincorporations.txt
    touch ${prefix}/DNA_comp_genome.txt
    touch ${prefix}/DNA_composition_sample.txt
    touch ${prefix}/DamagePlot.pdf
    touch ${prefix}/DamagePlot_five_prime.svg
    touch ${prefix}/DamagePlot_three_prime.svg
    touch ${prefix}/DamageProfiler.log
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
