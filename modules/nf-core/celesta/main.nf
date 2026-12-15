// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELESTA {
    tag id
    label 'process_medium'

    container "ghcr.io/schapirolabor/mcmicro-celesta:v0.0.2"

    input:
    record(
        id: String,
        img_data: Path,
        signature: Path,
        high_thresholds: Path,
        low_thresholds: Path?,
        celesta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        celltypes: file("*results.csv"),
        quality: file("*quality.csv"),
    )

    script:
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("celesta module was created only for Docker, Singularity or Podman. It does not support Conda!")
    }
    def args = celesta_args ?: ''
    def prefix = output_prefix ?: id
    def low_thresholds_cmd = low_thresholds ? "--low ${low_thresholds}" : ""

    """
    Rscript /local/CELESTA_CLI.R \\
        -i ${img_data} \\
        -s ${signature} \\
        --high ${high_thresholds} \\
        ${low_thresholds_cmd} \\
        -o . \\
        -t ${prefix} \\
        ${args}
    """

    stub:
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("celesta module was created only for Docker, Singularity or Podman. It does not support Conda!")
    }
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_celesta_stub_results.csv
    touch ${prefix}_stub_quality.csv
    """
}
