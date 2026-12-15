// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_BBMERGE {
    tag id
    label 'process_low'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        extra: List<Path>?,
        adapters: List<Path>?,
        net: Path?,
        save_insert_sizes: Boolean?,
        save_consensus_adapters: Boolean?,
        save_cardinality: Boolean?,
        bbmap_bbmerge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged: file("${prefix}_merged.fastq.gz"),
        unmerged: files("${prefix}*_unmerged.fastq.gz"),
        ihist: file("${prefix}_ihist.txt"),
        log: file("${prefix}.bbmerge.log"),
        insert_sizes: file("${prefix}.insert_sizes.txt", optional: true),
        consensus_adapters: file("${prefix}.consensus_adapters.fa", optional: true),
        cardinality: file("${prefix}.cardinality.txt", optional: true),
    )

    script:
    def args = bbmap_bbmerge_args ?: ''
    prefix = output_prefix ?: id
    def interleaved = reads.size() == 1
    def unmerged_out = interleaved
        ? ["${prefix}_unmerged.fastq.gz"]
        : ["${prefix}_1_unmerged.fastq.gz", "${prefix}_2_unmerged.fastq.gz"]
    def in_reads = interleaved ? "in=\"${reads[0].name}\"" : "in1=\"${reads[0].name}\" in2=\"${reads[1].name}\""
    def out_reads = interleaved
        ? "out=\"${prefix}_merged.fastq.gz\" outu=\"${unmerged_out[0]}\""
        : "out=\"${prefix}_merged.fastq.gz\" outu1=\"${unmerged_out[0]}\" outu2=\"${unmerged_out[1]}\""
    def extra_reads = extra ? "extra=\"${extra.collect { extra_file -> extra_file.name }.join(',')}\"" : ''
    def adapter_files = adapters ? "adapter=\"${adapters.collect { adapter_file -> adapter_file.name }.join(',')}\"" : ''
    def net_file = net ? "net=\"${net.name}\"" : ''
    def out_insert = save_insert_sizes ? "outinsert=\"${prefix}.insert_sizes.txt\"" : ''
    def out_adapters = save_consensus_adapters ? "outadapter=\"${prefix}.consensus_adapters.fa\"" : ''
    def out_cardinality = save_cardinality ? "outc=\"${prefix}.cardinality.txt\"" : ''

    """
    bbmerge.sh \\
        -Xmx${task.memory.toGiga()}g \\
        ${in_reads} \\
        ${out_reads} \\
        ${extra_reads} \\
        ${adapter_files} \\
        ${net_file} \\
        ihist="${prefix}_ihist.txt" \\
        ${out_insert} \\
        ${out_adapters} \\
        ${out_cardinality} \\
        threads=${task.cpus} \\
        ${args} \\
        &> "${prefix}.bbmerge.log"
    """

    stub:
    def args = bbmap_bbmerge_args ?: ''
    prefix = output_prefix ?: id
    def interleaved = reads.size() == 1
    def unmerged_out = interleaved
        ? ["${prefix}_unmerged.fastq.gz"]
        : ["${prefix}_1_unmerged.fastq.gz", "${prefix}_2_unmerged.fastq.gz"]
    def touch_reads = (["${prefix}_merged.fastq.gz"] + unmerged_out).collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_insert = save_insert_sizes ? "touch \"${prefix}.insert_sizes.txt\"" : ''
    def touch_adapters = save_consensus_adapters ? "touch \"${prefix}.consensus_adapters.fa\"" : ''
    def touch_cardinality = save_cardinality ? "touch \"${prefix}.cardinality.txt\"" : ''

    """
    echo "${args}"

    ${touch_reads}
    touch "${prefix}_ihist.txt"
    touch "${prefix}.bbmerge.log"
    ${touch_insert}
    ${touch_adapters}
    ${touch_cardinality}
    """
}
