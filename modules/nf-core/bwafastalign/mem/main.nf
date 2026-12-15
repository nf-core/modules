// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAFASTALIGN_MEM {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        index: Path,
        fasta: Path?,
        sort_bam: Boolean,
        bwafastalign_mem_args: String?,
        mbuffer_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("${prefix}.{sam,bam,cram}"),
        index: file("${prefix}.{csi,crai}", optional: true),
    )

    script:
    def args = bwafastalign_mem_args ?: ''
    def args2 = mbuffer_args ?: ''
    def args3 = samtools_args ?: ''
    prefix = output_prefix ?: id

    def samtools_command = sort_bam ? 'sort' : 'view'
    // mbuffer_args controls mbuffer options; inject default -m if not supplied
    def mbuffer_opts = args2.contains('-m') ? args2 : "-m 3072M ${args2}"
    def mbuffer_command = sort_bam ? "| mbuffer ${mbuffer_opts}" : ""
    // samtools_args controls samtools options; inject defaults for -@ and -m (sort only) if not supplied
    def samtools_threads_arg = args3.contains('-@') ? '' : '-@ 3'
    def samtools_mem_arg = (sort_bam && !args3.contains('-m')) ? '-m 1024M' : ''
    def samtools_opts = "${samtools_mem_arg} ${samtools_threads_arg} ${args3}"
    def extension = args3 ==~ /(?s).*(--output-fmt|-O)+\s+(\S+).*/ ? args3.replaceFirst(/(?s).*?(--output-fmt|-O)+\s+(\S+).*/, '$2').toLowerCase() : "bam"
    def reference = fasta && extension == "cram" ? "--reference ${fasta}" : ""
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }
    """
    INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`

    bwa-fastalign \\
        mem \\
        ${args} \\
        -t ${task.cpus} \\
        \$INDEX \\
        ${reads.join(' ')} \\
        ${mbuffer_command} \\
        | samtools ${samtools_command} ${samtools_opts} ${reference} -o ${prefix}.${extension} -
    """

    stub:

    def args3 = samtools_args ?: ''
    prefix = output_prefix ?: id
    def extension = args3 ==~ /(?s).*(--output-fmt|-O)+\s+(\S+).*/ ? args3.replaceFirst(/(?s).*?(--output-fmt|-O)+\s+(\S+).*/, '$2').toLowerCase() : "bam"
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }

    def create_index = extension == "cram"
        ? "touch ${prefix}.crai"
        : extension == "bam" ? "touch ${prefix}.csi" : ""
    """
    touch ${prefix}.${extension}
    ${create_index}
    """
}
