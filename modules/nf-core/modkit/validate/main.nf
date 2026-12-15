// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_VALIDATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // Multiple sample pairs can be supplied as list inputs; BAMs and BEDs are
    // paired by index and passed as repeated `--bam-and-bed <BAM> <BED>`.
    record(
        id: String,
        bams: List<Path>,
        bais: List<Path>,
        truth_beds: List<Path>,
        modkit_validate_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bams, "bams/?/*"
    stageAs bais, "bais/?/*"
    stageAs truth_beds, "truth/?/*"

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        log: file("*.log", optional: true),
    )

    script:
    def args = modkit_validate_args ?: ''
    def prefix = output_prefix ?: id
    if (bams.size() != truth_beds.size()) {
        error("MODKIT_VALIDATE: bams and truth_beds must have the same length (got ${bams.size()} vs ${truth_beds.size()})")
    }
    def pair_args = (0..<bams.size()).collect { i -> "--bam-and-bed ${bams[i]} ${truth_beds[i]}" }.join(' ')
    """
    modkit \\
        validate \\
        ${args} \\
        --threads ${task.cpus} \\
        ${pair_args} \\
        --out-filepath ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
