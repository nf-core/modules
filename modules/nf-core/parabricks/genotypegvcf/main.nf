// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_GENOTYPEGVCF {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path,
        parabricks_genotypegvcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }

    def args = parabricks_genotypegvcf_args ?: ''
    def prefix = output_prefix ?: id
    def output_file = "${prefix}.vcf"
    """
    pbrun \\
        genotypegvcf \\
        --ref ${fasta} \\
        --in-gvcf ${input} \\
        --out-vcf ${output_file} \\
        --num-threads ${task.cpus} \\
        --preserve-file-symlinks \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def output_file = "${prefix}.vcf"
    """
    touch ${output_file}
    """
}
