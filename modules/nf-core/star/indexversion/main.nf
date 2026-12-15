// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAR_INDEXVERSION {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        output_prefix: String?
    )

    output:
    record(
        index_version: file("*.txt")
    )

    script:
    def prefix = output_prefix ?: "index_version"
    """
    STAR --help | grep 'versionGenome' | sed -e 's/versionGenome[ \t]*//' | sed -e 's/ .*//'  > ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: "index_version"
    """
    STAR --help | grep 'versionGenome' | sed -e 's/versionGenome[ \t]*//' | sed -e 's/ .*//'  > ${prefix}.txt
    """
}
