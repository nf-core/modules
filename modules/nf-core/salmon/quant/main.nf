// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SALMON_QUANT {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path?,
        gtf: Path,
        transcript_fasta: Path?,
        salmon_quant_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix),
        json_info: file("*info.json", optional: true),
        lib_format_counts: file("*lib_format_counts.json", optional: true),
    )

    script:
    def args = salmon_quant_args ?: ''
    prefix = output_prefix ?: id

    // salmon's -a takes a BAM of reads already aligned to the transcriptome; anything else is reads mode
    def alignment_mode = "${reads[0]}".endsWith('.bam')

    def transcript_fasta_file = transcript_fasta
    def index_dir = index

    def reference
    def input_reads
    if (alignment_mode) {
        if (!transcript_fasta_file) {
            error("[Salmon Quant] Alignment mode needs 'transcript_fasta' to be provided as the reference (BAM input detected for sample '${id}').")
        }
        reference = "-t ${transcript_fasta}"
        input_reads = "-a ${reads.join(' ')}"
    }
    else {
        if (!index_dir) {
            error("[Salmon Quant] Reads mode needs 'index' to be provided as a salmon index directory (no BAM input detected for sample '${id}').")
        }
        def reads1 = single_end ? reads : (0..<reads.size()).findAll { ix -> ix % 2 == 0 }.collect { ix -> reads[ix] }.toList()
        def reads2 = single_end ? [] : (0..<reads.size()).findAll { ix -> ix % 2 == 1 }.collect { ix -> reads[ix] }.toList()
        reference = "--index ${index}"
        input_reads = single_end ? "-r ${reads1.join(" ")}" : "-1 ${reads1.join(" ")} -2 ${reads2.join(" ")}"
    }

    """
    salmon quant \\
        --geneMap ${gtf} \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${input_reads} \\
        ${args} \\
        -o ${prefix}

    if [ -f ${prefix}/aux_info/meta_info.json ]; then
        cp ${prefix}/aux_info/meta_info.json "${prefix}_meta_info.json"
    fi
    if [ -f ${prefix}/lib_format_counts.json ]; then
        cp ${prefix}/lib_format_counts.json "${prefix}_lib_format_counts.json"
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}_meta_info.json
    touch ${prefix}_lib_format_counts.json
    """
}
