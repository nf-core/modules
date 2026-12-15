// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICOUNTMINI_PEAKS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        sigxls: Path,
        icountmini_peaks_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        peaks: file("*.peaks.bed.gz"),
    )

    script:
    def args = icountmini_peaks_args ?: ''
    def prefix = output_prefix ?: id
    """
    iCount-Mini peaks \\
        ${bed} \\
        ${sigxls} \\
        ${prefix}.peaks.bed.gz \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.peaks.bed.gz
    """
}
