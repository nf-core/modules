// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_POSTMASK {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        maf: Path,
        last_postmask_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        maf: file("*.maf.gz"),
    )

    script:
    def args = last_postmask_args ?: ''
    def prefix = output_prefix ?: id
    if ("${maf}" == "${prefix}.maf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    set -o pipefail
    last-postmask ${args} ${maf} | gzip --no-name > ${prefix}.maf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${maf}" == "${prefix}.maf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.maf.gz
    """
}
