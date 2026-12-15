// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHAPEIT5_PHASECOMMON {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        pedigree: Path?,
        region: String,
        reference: Path?,
        reference_index: Path?,
        scaffold: Path?,
        scaffold_index: Path?,
        map: Path?,
        shapeit5_phasecommon_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phased_variant: file("*.{bcf,graph,bh}"),
    )

    script:
    def args = shapeit5_phasecommon_args ?: ''
    def prefix = output_prefix ?: id

    def extension = args.contains("--output-format bcf")
        ? "bcf"
        : args.contains("--output-format graph")
            ? "graph"
            : args.contains("--output-format bh")
                ? "bh"
                : "bcf"

    if ("${input}" == "${prefix}.${extension}") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    def map_command = map ? "--map ${map}" : ""
    def reference_command = reference ? "--reference ${reference}" : ""
    def scaffold_command = scaffold ? "--scaffold ${scaffold}" : ""
    def pedigree_command = pedigree ? "--pedigree ${pedigree}" : ""

    """
    SHAPEIT5_phase_common \\
        ${args} \\
        --input ${input} \\
        ${map_command} \\
        ${reference_command} \\
        ${scaffold_command} \\
        ${pedigree_command} \\
        --region ${region} \\
        --thread ${task.cpus} \\
        --output ${prefix}.${extension}
    """

    stub:
    def args = shapeit5_phasecommon_args ?: ''
    def prefix = output_prefix ?: id

    def extension = args.contains("--output-format bcf")
        ? "bcf"
        : args.contains("--output-format graph")
            ? "graph"
            : args.contains("--output-format bh")
                ? "bh"
                : "bcf"
    """
    touch ${prefix}.${extension}
    """
}
