// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TELOGATOR2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        reads_index: Path,
        fasta: Path?,
        fai: Path?,
        telogator2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tlens: file("${prefix}/tlens_by_allele.tsv"),
        plots: files("${prefix}/*.png"),
        cmd: file("${prefix}/qc/cmd.txt"),
        stats: file("${prefix}/qc/stats.txt"),
        qc_readlens: file("${prefix}/qc/qc_readlens.png"),
        readlens: file("${prefix}/qc/readlens.npz"),
        rng: file("${prefix}/qc/rng.txt"),
    )

    script:
    def args = telogator2_args ?: ''
    prefix = output_prefix ?: id
    def ref_arg = fasta ? "--ref ${fasta}" : ""
    """
    telogator2 \\
        -i ${reads} \\
        -o ${prefix} \\
        -p ${task.cpus} \\
        ${ref_arg} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/qc
    touch ${prefix}/tlens_by_allele.tsv
    touch ${prefix}/all_final_alleles.png
    touch ${prefix}/violin_atl.png
    touch ${prefix}/qc/cmd.txt
    touch ${prefix}/qc/qc_readlens.png
    touch ${prefix}/qc/readlens.npz
    touch ${prefix}/qc/rng.txt
    touch ${prefix}/qc/stats.txt
    """
}
