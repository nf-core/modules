// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_MAFSWAP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        maf: Path,
        last_mafswap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        maf: file("*.maf.gz"),
    )

    script:
    def args = last_mafswap_args ?: ''
    def prefix = output_prefix ?: id
    """
    set -o pipefail
    maf-swap ${args} ${maf} | gzip --no-name > ${prefix}.swapped.maf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.swapped.maf.gz
    """
}
