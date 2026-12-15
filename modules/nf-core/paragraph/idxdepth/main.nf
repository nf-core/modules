// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARAGRAPH_IDXDEPTH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path,
        fasta_fai: Path,
        paragraph_idxdepth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        depth: file("*.json"),
        binned_depth: file("*.tsv", optional: true),
    )

    script:
    def args = paragraph_idxdepth_args ?: ''
    def prefix = output_prefix ?: id
    def type = input.extension
    def output_bins = type == "cram" ? "--output-bins ${prefix}.tsv" : ""
    if (type == "cram" && workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("PARAGRAPH_IDXDEPTH module does not support Conda with CRAM input. Please use Docker / Singularity / Podman instead.")
    }
    """
    idxdepth \\
        --bam ${input} \\
        --reference ${fasta} \\
        --threads ${task.cpus} \\
        --output ${prefix}.json \\
        ${output_bins} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def type = input.extension
    def output_bins = type == "cram" ? "touch ${prefix}.tsv" : ""
    if (type == "cram" && workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("PARAGRAPH_IDXDEPTH module does not support Conda with CRAM input. Please use Docker / Singularity / Podman instead.")
    }
    """
    touch ${prefix}.json
    ${output_bins}
    """
}
