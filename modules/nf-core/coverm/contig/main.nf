// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COVERM_CONTIG {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: List<Path>,
        reference: Path?,
        bam_input: Boolean,
        interleaved: Boolean,
        enable_bam_output: Boolean,
        coverm_contig_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coverage: file('*.depth.tsv'),
        bam: files('*.bam', optional: true),
    )

    script:
    def args = coverm_contig_args ?: ""
    def prefix = output_prefix ?: id
    def fastq_input = single_end ? "--single" : interleaved ? "--interleaved" : "--coupled"
    def input_type = bam_input ? "--bam-files" : fastq_input

    def reference_str = bam_input ? "" : "--reference ${reference}"
    def bam_output_str = enable_bam_output ? "--bam-file-cache-directory _bam_cache/" : ""
    """
    TMPDIR=.

    coverm contig \\
        --threads ${task.cpus} \\
        ${input_type} ${input.join(' ')} \\
        ${reference_str} \\
        ${bam_output_str} \\
        ${args} \\
        --output-file ${prefix}.depth.tsv

    mv _bam_cache/*.bam . || true
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.depth.tsv
    touch ${prefix}.bam
    """
}
