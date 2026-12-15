// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_CLUMPIFY {
    tag id
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        bbmap_clumpify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*.clumped.fastq.gz"),
        log: file("${prefix}.clumpify.log"),
    )

    script:
    def args = bbmap_clumpify_args ?: ''
    prefix = output_prefix ?: id
    reads_out = single_end
        ? ["${prefix}.clumped.fastq.gz"]
        : ["${prefix}_1.clumped.fastq.gz", "${prefix}_2.clumped.fastq.gz"]
    def raw = single_end ? "in=\"${reads[0].name}\"" : "in1=\"${reads[0].name}\" in2=\"${reads[1].name}\""
    def clumped = single_end ? "out=\"${reads_out[0]}\"" : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    // with usetmpdir=t the temp files would otherwise go to $TMPDIR, outside the task directory
    """
    clumpify.sh \\
        -Xmx${task.memory.toGiga()}g \\
        ${raw} \\
        ${clumped} \\
        threads=${task.cpus} \\
        tmpdir=. \\
        ${args} \\
        >| "${prefix}.clumpify.log" 2>&1
    """

    stub:
    def args = bbmap_clumpify_args ?: ''
    prefix = output_prefix ?: id
    reads_out = single_end
        ? ["${prefix}.clumped.fastq.gz"]
        : ["${prefix}_1.clumped.fastq.gz", "${prefix}_2.clumped.fastq.gz"]
    def output_command = reads_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    """
    echo "${args}"

    touch "${prefix}.clumpify.log"
    ${output_command}
    """
}
