// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_FASTA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: Path,
        interleave: Boolean,
        samtools_fasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: files("*_{1,2}.fasta.gz", optional: true),
        interleaved: file("*_interleaved.fasta.gz", optional: true),
        singleton: file("*_singleton.fasta.gz", optional: true),
        other: file("*_other.fasta.gz", optional: true),
    )

    script:
    def args = samtools_fasta_args ?: ''
    def prefix = output_prefix ?: id
    def output = interleave && !single_end
        ? "| bgzip > ${prefix}_interleaved.fasta.gz"
        : single_end
            ? "-1 ${prefix}_1.fasta.gz -s ${prefix}_singleton.fasta.gz"
            : "-1 ${prefix}_1.fasta.gz -2 ${prefix}_2.fasta.gz -s ${prefix}_singleton.fasta.gz"
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        fasta \\
        ${args} \\
        --threads ${task.cpus - 1} \\
        -0 ${prefix}_other.fasta.gz \\
        ${input} \\
        ${output}
    """

    stub:
    def prefix = output_prefix ?: id
    def outputs = []
    if (interleave && !single_end) {
        outputs = outputs + ["echo | bgzip -c > ${prefix}_interleaved.fasta.gz"]
    }
    else if (single_end) {
        outputs = outputs + ["echo | bgzip -c > ${prefix}_1.fasta.gz"]
        outputs = outputs + ["echo | bgzip -c > ${prefix}_singleton.fasta.gz"]
    }
    else {
        outputs = outputs + ["echo | bgzip -c > ${prefix}_1.fasta.gz"]
        outputs = outputs + ["echo | bgzip -c > ${prefix}_2.fasta.gz"]
        outputs = outputs + ["echo | bgzip -c > ${prefix}_singleton.fasta.gz"]
    }
    outputs = outputs + ["echo | bgzip -c > ${prefix}_other.fasta.gz"]

    """
    ${outputs.join('\n')}
    """
}
