// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MUTSERVE_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        index: Path?,
        fasta: Path,
        mutserve_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz", optional: true),
        raw: file("*.txt", optional: true),
        fasta: file("*.fasta", optional: true),
    )

    script:
    def args = mutserve_call_args ?: ''
    def prefix = output_prefix ?: id
    """
    mutserve call \\
        ${args} \\
        --reference ${fasta} \\
        --threads ${task.cpus} \\
        --output ${prefix}.vcf.gz \\
        ${reads}
    """

    stub:
    def args = mutserve_call_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.txt
    touch ${prefix}.fasta
    """
}
