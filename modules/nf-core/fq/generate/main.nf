// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FQ_GENERATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fq_generate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.fastq.gz"),
    )

    script:
    def args = fq_generate_args ?: ''
    def prefix = output_prefix ?: id
    """
    fq generate \\
        ${args} \\
        ${prefix}_R1.fastq.gz ${prefix}_R2.fastq.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_R1.fastq.gz
    echo "" | gzip > ${prefix}_R2.fastq.gz
    """
}
