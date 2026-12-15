// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LIMA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ccs: Path,
        primers: Path,
        lima_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        counts: file("*.counts"),
        report: file("*.report"),
        summary: file("*.summary"),
        bam: file("*.bam", optional: true),
        pbi: file("*.bam.pbi", optional: true),
        fasta: file("*.{fa,fasta}", optional: true),
        fastagz: file("*.{fa.gz,fasta.gz}", optional: true),
        fastq: file("*.fastq", optional: true),
        fastqgz: file("*.fastq.gz", optional: true),
        xml: file("*.xml", optional: true),
        json: file("*.json", optional: true),
        clips: file("*.clips", optional: true),
        guess: file("*.guess", optional: true),
    )

    script:
    def args = lima_args ?: ''
    def prefix = output_prefix ?: id
    if ("${ccs}" == "${prefix}.bam") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    if ("${ccs}" == "${prefix}.fasta") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    if ("${ccs}" == "${prefix}.fasta.gz") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    if ("${ccs}" == "${prefix}.fastq") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }
    if ("${ccs}" == "${prefix}.fastq.gz") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    """
    OUT_EXT=""

    if [[ ${ccs} =~ bam\$ ]]; then
        OUT_EXT="bam"
    elif [[ ${ccs} =~ fasta\$ ]]; then
        OUT_EXT="fasta"
    elif [[ ${ccs} =~ fasta.gz\$ ]]; then
        OUT_EXT="fasta.gz"
    elif [[ ${ccs} =~ fastq\$ ]]; then
        OUT_EXT="fastq"
    elif [[ ${ccs} =~ fastq.gz\$ ]]; then
        OUT_EXT="fastq.gz"
    fi

    lima \\
        ${ccs} \\
        ${primers} \\
        ${prefix}.\$OUT_EXT \\
        -j ${task.cpus} \\
        ${args}
    """

    stub:
    """
    touch dummy.counts
    touch dummy.report
    touch dummy.summary
    """
}
