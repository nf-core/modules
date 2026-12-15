// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RATTLE_POLISH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        consensi: Path,
        rattle_polish_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        transcriptome: file("${prefix}.transcriptome.fq"),
        summary: file("${prefix}.polish_summary.tsv", optional: true),
        log: file("${prefix}.log"),
    )

    script:
    def args = rattle_polish_args ?: ''
    prefix = output_prefix ?: id
    """
    rattle polish \\
        ${args} \\
        -i ${consensi} \\
        -o . \\
        -t ${task.cpus} \\
        2>| >(tee ${prefix}.log >&2)

    mv transcriptome.fq ${prefix}.transcriptome.fq
    if [[ -f polish_summary.tsv ]]; then
        mv polish_summary.tsv ${prefix}.polish_summary.tsv
    fi
    """

    stub:
    def args = rattle_polish_args ?: ''
    prefix = output_prefix ?: id
    def summary = args.contains('--summary') ? "printf 'transcript_cluster_0, gene_cluster_0, new_cluster_0\\n' > ${prefix}.polish_summary.tsv" : ''
    """
    printf '@transcript_cluster_0 gene_cluster_0 generated_from_transcript_clusters=1 total_reads=1 labels=\\nACGT\\n+\\nIIII\\n' > ${prefix}.transcriptome.fq
    touch ${prefix}.log
    ${summary}
    """
}
