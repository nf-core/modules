// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_FQ2FA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        seqkit_fq2fa_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fa.gz"),
    )

    script:
    def args = seqkit_fq2fa_args ?: ''
    def prefix = output_prefix ?: id
    """
    seqkit \\
        fq2fa \\
        ${args} \\
        -j ${task.cpus} \\
        -o ${prefix}.fa.gz \\
        ${fastq}
    """

    stub:
    def args = seqkit_fq2fa_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.fa.gz
    """
}
