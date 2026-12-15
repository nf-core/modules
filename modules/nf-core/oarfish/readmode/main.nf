// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OARFISH_READMODE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path,
        novel: Path?,
        seq_tech: String,
        oarfish_readmode_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        quant: file("${prefix}.quant"),
        meta_info: file("${prefix}.meta_info.json"),
        ambig_info: file("${prefix}.ambig_info.tsv"),
        infreps: file("${prefix}.infreps.pq", optional: true),
        prob: file("${prefix}.prob.lz4", optional: true),
    )

    script:
    def args = oarfish_readmode_args ?: ''
    prefix = output_prefix ?: id
    def transcriptome = fasta.name.endsWith('.oar')
        ? "--index ${fasta}"
        : fasta.name.endsWith('.fa') || fasta.name.endsWith('.fasta') ? "--annotated ${fasta}" : ''
    def novel_transcripts = novel ? "--novel ${novel}" : ""

    // check if valid seq_tech is provided
    def valid_seq_tech = ['pac-bio', 'pac-bio-hifi', 'ont-cdna', 'ont-drna']
    if (!valid_seq_tech.contains(seq_tech)) {
        error("Invalid seq_tech: ${seq_tech}. Valid options are: ${valid_seq_tech.join(', ')}")
    }

    """
    oarfish \\
        --reads ${reads} \\
        --seq-tech ${seq_tech} \\
        ${transcriptome} \\
        ${novel_transcripts} \\
        -o ${prefix} \\
        --threads ${task.cpus} \\
        --filter-group no-filters \\
        --model-coverage \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.quant
    touch ${prefix}.ambig_info.tsv
    touch ${prefix}.infreps.pq
    touch ${prefix}.prob.lz4
    touch ${prefix}.meta_info.json
    """
}
