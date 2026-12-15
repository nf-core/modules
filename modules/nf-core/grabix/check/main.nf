// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRABIX_CHECK {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path
    )

    output:
    record(
        id: id,
        compress_bgzip: stdout(),
    )

    script:
    """
    grabix check ${input} | tr -d '\\n'
    """

    stub:
    """
    echo yes | tr -d '\\n'
    """
}
