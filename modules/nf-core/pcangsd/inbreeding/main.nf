// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PCANGSD_INBREEDING {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        beagle_file: Path,
        pcangsd_inbreeding_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        inbreeding_coefficients: file("*.inbreed.samples"),
    )

    script:
    def args = pcangsd_inbreeding_args ?: ''
    def prefix = output_prefix ?: id

    """
    pcangsd \\
        --threads ${task.cpus} \\
        --beagle ${beagle_file} \\
        --inbreed-samples \\
        --out ${prefix} \\
        ${args}
    """

    stub:
    def args = pcangsd_inbreeding_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.inbreed.samples
    """
}
