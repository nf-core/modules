// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RBT_VCFSPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        numchunks: Integer?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bcfchunks: files("*.bcf"),
    )

    script:
    // No args because tool does not accept args, only stdin/stdout
    def prefix = output_prefix ?: id
    def chunks = numchunks ? (numchunks - 1) : 15
    """
    rbt vcf-split \\
        ${vcf} \\
        ${prefix}.{0..${chunks}}.bcf
    """

    stub:
    def prefix = output_prefix ?: id
    def chunks = numchunks ? (numchunks - 1) : 15
    def bcf_files = (0..chunks).collect { items -> "${prefix}.${items}.bcf" }.join(' ')
    """
    touch ${bcf_files}
    """
}
