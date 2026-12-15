// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENRICH {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        treatment_bam: List<Path>,
        control_bam: List<Path>?,
        blacklist_bed: Path?,
        genrich_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        peak: file("*.narrowPeak"),
        bedgraph_pvalues: file("*.pvalues.bedGraph", optional: true),
        bedgraph_pileup: file("*.pileup.bedGraph", optional: true),
        bed_intervals: file("*.intervals.bed", optional: true),
        duplicates: file("*.duplicates.txt", optional: true)
    )

    script:
    def args       = genrich_args    ?: ""
    def prefix     = output_prefix   ?: id
    def treatment  = treatment_bam   ? "-t ${treatment_bam.join(',')}"   : ""
    def control    = control_bam     ? "-c ${control_bam.join(',')}"     : ""
    def blacklist  = blacklist_bed   ? "-E ${blacklist_bed}"             : ""

    if (single_end && (!args.contains("-y") && !args.contains("-w"))) {
        log.info('[Genrich] Single-end data can only be analyzed if unpaired alignments are kept (-y or -w <int>), defaulting to -y option.')
        args = "-y ${args}"
    }
    if (args.contains("-R") && !args.contains("-r")) {
        log.info('[Genrich] Duplicates can only be saved if they are filtered out, defaulting to -r option (Remove PCR duplicates).')
        args = "-r ${args}"
    }
    """
    Genrich \\
        ${args} \\
        ${treatment} \\
        ${control} \\
        ${blacklist} \\
        -o ${prefix}.narrowPeak
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.narrowPeak
    """
}
