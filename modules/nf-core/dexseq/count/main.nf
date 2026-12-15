// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEXSEQ_COUNT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        gff: Path,
        dexseq_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        counts: file("*.txt"),
    )

    script:
    def args = dexseq_count_args ?: ''
    def prefix = output_prefix ?: id
    def paired = single_end ? 'no' : 'yes'
    // The script ships with the DEXSeq R package and is not on the PATH.
    // With HTSeq 2 it quotes the feature IDs, which DEXSeqDataSetFromHTSeq cannot read.
    """
    dexseq_scripts=\$(Rscript -e 'cat(system.file("python_scripts", package = "DEXSeq"))')

    python \${dexseq_scripts}/dexseq_count.py \\
        --paired ${paired} \\
        --format bam \\
        --order pos \\
        ${args} \\
        ${gff} \\
        ${bam} \\
        ${prefix}.txt

    sed -i 's/"//g' ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
