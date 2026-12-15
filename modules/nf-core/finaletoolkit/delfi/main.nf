// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FINALETOOLKIT_DELFI {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        genome_2bit: Path,
        chromosome_sizes: Path,
        bins: Path,
        finaletoolkit_delfi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = finaletoolkit_delfi_args ?: ''
    def prefix = output_prefix ?: "${id}_delfi"
    """
    finaletoolkit \\
        delfi \\
        -w ${task.cpus} \\
        ${bam} \\
        ${chromosome_sizes} \\
        ${genome_2bit} \\
        ${bins} \\
        ${args} \\
        -o "${prefix}.bed"
    """

    stub:
    def args = finaletoolkit_delfi_args ?: ''
    def prefix = output_prefix ?: "${id}_delfi"
    """
    echo ${args}

    touch ${prefix}.bed
    """
}
