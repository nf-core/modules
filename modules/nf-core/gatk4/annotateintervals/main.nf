// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_ANNOTATEINTERVALS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: List<Path>,
        fasta: Path,
        fasta_fai: Path,
        dict: Path,
        mappable_regions: Path?,
        mappable_regions_tbi: Path?,
        segmental_duplication_regions: Path?,
        segmental_duplication_regions_tbi: Path?,
        gatk4_annotateintervals_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        annotated_intervals: file("*.tsv"),
    )

    script:
    def args = gatk4_annotateintervals_args ?: ''
    def prefix = output_prefix ?: id

    def inputs = intervals.collect { interval -> "--intervals ${interval}" }.join(" ")
    def mappability_track = mappable_regions ? "--mappability-track ${mappable_regions}" : ""
    def segmental_duplication_tracks = segmental_duplication_regions ? "--segmental-duplication-track ${segmental_duplication_regions}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK AnnotateIntervals] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        AnnotateIntervals \\
        ${inputs} \\
        --reference ${fasta} \\
        --output ${prefix}.tsv \\
        ${mappability_track} \\
        ${segmental_duplication_tracks} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
