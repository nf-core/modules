// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_STARFUSION {
    tag id
    label 'process_high'
    label 'process_gpu'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"

    input:
    record(
        id: String,
        chimeric_junction: Path,
        genome_lib_dir: Path,
        parabricks_starfusion_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fusions: file("fusion_predictions.tsv"),
        abridged: file("fusion_predictions.abridged.tsv"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = parabricks_starfusion_args ?: ''
    def prefix = output_prefix ?: id

    def num_gpus = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    """
    pbrun \\
        starfusion \\
        --chimeric-junction ${chimeric_junction} \\
        --genome-lib-dir ${genome_lib_dir} \\
        --output-dir ${prefix}_starfusion \\
        ${num_gpus} \\
        --preserve-file-symlinks \\
        ${args}

    mv ${prefix}_starfusion/fusion_predictions.tsv .
    mv ${prefix}_starfusion/fusion_predictions.abridged.tsv .
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> ['conda', 'mamba'].contains(p) }.size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    touch fusion_predictions.tsv
    touch fusion_predictions.abridged.tsv
    """
}
