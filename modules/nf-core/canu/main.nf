// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CANU {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        mode: String,
        genomesize: String,
        canu_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.report"),
        assembly: file("*.contigs.fasta.gz", optional: true),
        contigs: file("*.unassembled.fasta.gz"),
        corrected_reads: file("*.correctedReads.fasta.gz", optional: true),
        corrected_trimmed_reads: file("*.trimmedReads.fasta.gz", optional: true),
        metadata: file("*.contigs.layout", optional: true),
        contig_position: file("*.contigs.layout.readToTig", optional: true),
        contig_info: file("*.contigs.layout.tigInfo", optional: true),
    )

    script:
    def args = canu_args ?: ''
    def prefix = output_prefix ?: id
    def valid_mode = ["-pacbio", "-nanopore", "-pacbio-hifi"]
    if (!valid_mode.contains(mode)) {
        error("Unrecognised mode to run Canu. Options: ${valid_mode.join(', ')}")
    }
    """
    canu \\
        -p ${prefix} \\
        genomeSize=${genomesize} \\
        ${args} \\
        maxThreads=${task.cpus} \\
        ${mode} ${reads.join(' ')}

    gzip *.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    def args = canu_args ?: ''
    def trimmed_cmd = args.contains("-trimmed") ? "-trimmed" : ""
    def corrected_cmd = args.contains("-corrected") ? "-corrected" : ""
    """
    echo "" | gzip > ${prefix}.contigs.fasta.gz
    echo "" | gzip > ${prefix}.unassembled.fasta.gz
    if [ "${corrected_cmd}" != "" ]; then
        echo "" | gzip > ${prefix}.correctedReads.fasta.gz
    fi

    if [ "${trimmed_cmd}" != "" ]; then
        echo "" | gzip > ${prefix}.trimmedReads.fasta.gz
    fi
    touch ${prefix}.contigs.layout
    touch ${prefix}.contigs.layout.readToTig
    touch ${prefix}.contigs.layout.tigInfo
    touch ${prefix}.report
    """
}
