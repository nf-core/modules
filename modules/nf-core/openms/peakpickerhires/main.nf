// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_PEAKPICKERHIRES {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mzml: Path,
        openms_peakpickerhires_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mzml: file("*.mzML"),
    )

    script:
    def args = openms_peakpickerhires_args ?: ''
    def prefix = output_prefix ?: id

    """
    PeakPickerHiRes \\
        -in ${mzml} \\
        -out ${prefix}.mzML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.mzML
    """
}
