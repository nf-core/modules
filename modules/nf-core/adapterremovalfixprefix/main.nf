// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ADAPTERREMOVALFIXPREFIX {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        adapterremovalfixprefix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fixed_fastq: file("*.fq.gz"),
    )

    script:
    def args = adapterremovalfixprefix_args ?: ''
    def prefix = output_prefix ?: id
    if ("${fastq}" == "${prefix}.fq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    AdapterRemovalFixPrefix \\
        ${fastq} \\
        ${args} \\
        | gzip > ${prefix}.fq.gz
    """

    stub:
    def args = adapterremovalfixprefix_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.fq.gz
    """
}
