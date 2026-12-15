// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DIANN_INSILICOLIBRARYGENERATION {
    tag "${fasta.name}"
    label 'process_medium'

    container "docker.io/biocontainers/diann:v1.8.1_cv1"

    input:
    record(
        id: String,
        fasta: Path,
        diann_insilicolibrarygeneration_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predict_speclib: file("*.predicted.speclib"),
        log: file("*.log")
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DIANN_INSILICOLIBRARYGENERATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = diann_insilicolibrarygeneration_args ?: ''
    def prefix = output_prefix ?: id

    """
    diann \\
            --fasta ${fasta} \\
            --fasta-search \\
            --threads ${task.cpus} \\
            --predictor \\
            --gen-spec-lib \\
            ${args}

    cp *lib.log.txt ${prefix}.log
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("DIANN_INSILICOLIBRARYGENERATION module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.predicted.speclib
    touch ${prefix}.log
    """
}
