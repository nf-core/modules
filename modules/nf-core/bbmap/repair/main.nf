// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_REPAIR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        bbmap_repair_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        repaired: files("${prefix}*_repaired.fastq.gz"),
        singleton: file("${prefix}_singleton.fastq.gz"),
        log: file("${prefix}.repair.sh.log"),
    )

    script:
    def args = bbmap_repair_args ?: ''
    prefix = output_prefix ?: id
    def reads_list = reads
    def num_reads = reads_list.size()
    if (num_reads > 2) {
        error("bbmap/repair expects one interleaved FASTQ or two paired FASTQ files, got ${num_reads}")
    }
    def repaired_out = num_reads == 1
        ? ["${prefix}_repaired.fastq.gz"]
        : ["${prefix}_1_repaired.fastq.gz", "${prefix}_2_repaired.fastq.gz"]
    def output_names = repaired_out + ["${prefix}_singleton.fastq.gz"]
    if (reads_list.any { read -> output_names.any { name -> name == read.name } }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def in_reads = num_reads == 1 ? "in=\"${reads_list[0].name}\"" : "in=\"${reads_list[0].name}\" in2=\"${reads_list[1].name}\""
    def out_reads = num_reads == 1 ? "out=\"${repaired_out[0]}\"" : "out=\"${repaired_out[0]}\" out2=\"${repaired_out[1]}\""
    """
    repair.sh \\
        -Xmx${task.memory.toGiga()}g \\
        ${in_reads} \\
        ${out_reads} \\
        outs="${prefix}_singleton.fastq.gz" \\
        threads=${task.cpus} \\
        ${args} \\
        &> "${prefix}.repair.sh.log"
    """

    stub:
    def args = bbmap_repair_args ?: ''
    prefix = output_prefix ?: id
    def reads_list = reads
    def num_reads = reads_list.size()
    if (num_reads > 2) {
        error("bbmap/repair expects one interleaved FASTQ or two paired FASTQ files, got ${num_reads}")
    }
    def repaired_out = num_reads == 1
        ? ["${prefix}_repaired.fastq.gz"]
        : ["${prefix}_1_repaired.fastq.gz", "${prefix}_2_repaired.fastq.gz"]
    def output_names = repaired_out + ["${prefix}_singleton.fastq.gz"]
    if (reads_list.any { read -> output_names.any { name -> name == read.name } }) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def touch_repaired = repaired_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    """
    echo "${args}"

    touch "${prefix}.repair.sh.log"
    ${touch_repaired}
    echo '' | gzip > "${prefix}_singleton.fastq.gz"
    """
}
