// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WISECONDORX_GENDER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        npz: Path,
        reference: Path
    )

    output:
    record(
        id: id,
        gender: stdout(),
    )

    script:
    """
    WisecondorX gender \\
        ${npz} \\
        ${reference}
    """

    stub:
    """
    echo male
    """
}
