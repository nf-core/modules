// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLOTSR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        syri: List<Path>,
        fastas: List<Path>,
        genomes: Path,
        bedpe: Path?,
        markers: Path?,
        tracks: Path?,
        chrord: Path?,
        chrname: Path?,
        plotsr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: file("*.png"),
    )

    script:
    def args = plotsr_args ?: ''
    def prefix = output_prefix ?: id
    def syri_arg = syri.collect { syri_file -> "--sr ${syri_file}" }.join(' ')
    def bedpe_arg = bedpe ? "--bedpe ${bedpe}" : ''
    def markers_arg = markers ? "--markers ${markers}" : ''
    def tracks_arg = tracks ? "--tracks ${tracks}" : ''
    def chrord_arg = chrord ? "--chrord ${chrord}" : ''
    def chrname_arg = chrname ? "--chrname ${chrname}" : ''
    """
    plotsr \\
        ${syri_arg} \\
        --genomes ${genomes} \\
        ${bedpe_arg} \\
        ${markers_arg} \\
        ${tracks_arg} \\
        ${chrord_arg} \\
        ${chrname_arg} \\
        ${args} \\
        -o ${prefix}.png
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.png
    """
}
