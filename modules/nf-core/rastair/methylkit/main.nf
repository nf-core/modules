// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_METHYLKIT {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rastair_call_txt: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        methylkit: file("*methylkit.txt.gz"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    cat ${rastair_call_txt} | rastair_call_to_methylkit.sh | gzip -c > ${prefix}.rastair_methylkit.txt.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.rastair_methylkit.txt.gz
    """
}
