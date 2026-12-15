// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_APPLYBQSR {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path?,
        bqsr_table: Path,
        intervals: List<Path>?,
        fasta: Path,
        output_fmt: String,
        parabricks_applybqsr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        bai: file("*.bai", optional: true),
        cram: file("*.cram", optional: true),
        crai: file("*.crai", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_applybqsr_args ?: ''
    def prefix = output_prefix ?: id
    def extension = output_fmt
    def interval_command = intervals ? intervals.collect { interval -> "--interval-file ${interval}" }.join(' ') : ""
    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    """
    pbrun \\
        applybqsr \\
        --ref ${fasta} \\
        --in-bam ${input} \\
        --in-recal-file ${bqsr_table} \\
        ${interval_command} \\
        --out-bam ${prefix}.${extension} \\
        --num-threads ${task.cpus} \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def extension = output_fmt
    def extension_index = output_fmt == "cram" ? "crai" : "bai"
    """
    touch ${prefix}.${extension}
    touch ${prefix}.${extension}.${extension_index}
    """
}
