// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_EXTRACTCALLS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path?,
        fai: Path?,
        modkit_extractcalls_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv{,.gz}"),
        log: file("*.log", optional: true),
    )

    script:
    def args = modkit_extractcalls_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ''
    def out_suffix = args.tokenize().contains('--bgzf') ? 'tsv.gz' : 'tsv'
    """
    modkit \\
        extract \\
        calls \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${bam} \\
        ${prefix}.${out_suffix}
    """

    stub:
    def args = modkit_extractcalls_args ?: ''
    def prefix = output_prefix ?: id
    def out_suffix = args.tokenize().contains('--bgzf') ? 'tsv.gz' : 'tsv'
    def make_out = out_suffix == 'tsv.gz' ? "echo | gzip > ${prefix}.${out_suffix}" : "touch ${prefix}.${out_suffix}"
    """
    ${make_out}
    """
}
