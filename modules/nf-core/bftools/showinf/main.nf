// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BFTOOLS_SHOWINF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        image: Path,
        bftools_showinf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xml: file("*.xml.gz"),
    )

    script:
    def args = bftools_showinf_args ?: ''
    def prefix = output_prefix ?: id
    """
    export BF_FLAGS='-XX:+PerfDisableSharedMem'
    showinf -nopix -no-upgrade -omexml-only \\
        ${args} \\
        ${image} | gzip > ${prefix}.xml.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.xml.gz
    """
}
