// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PANTERAGA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genomes: List<Path>,
        seed: String?,
        panteraga_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        te_consensus_passed_fasta: file("*-pantera-final-pass.fa"),
        te_consensus_fasta: file("*-pantera-final.fa"),
        te_stats: file("*-pantera-final.stats.tsv"),
        alignments: files("alignments/*.maf"),
        annotations: files("annotations/*.bed"),
        onealn: files("*.1aln", optional: true),
        panteraga_log: file("*.log", optional: true),
    )

    script:
    def args = panteraga_args ?: ''
    def prefix = output_prefix ?: id
    def seed_arg = args.contains("--seed") || args.contains("-r") ? "" : seed ? "--seed ${seed}" : ""
    """
    for file in ${genomes.join(' ')}; do
        echo \${file} >> genomes.txt
    done

    panteraGA \\
        ${args} \\
        ${seed_arg} \\
        --genomes genomes.txt \\
        -T ${task.cpus} \\
        -b ${prefix} \\
        -o .

    mv pantera.log ${prefix}.pantera.log
    """

    stub:
    def args = panteraga_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir alignments
    mkdir annotations
    touch ${prefix}-pantera-final-pass.fa
    touch ${prefix}-pantera-final.fa
    touch ${prefix}-pantera-final.stats.tsv
    touch ${prefix}.pantera.log

    for f in "Copia_1.${prefix}.LTR.Copia.maf" "DNA_4.${prefix}.DNA.maf" "I.Jockey_1.${prefix}.LINE.I.Jockey.maf"; do
        touch alignments/\${f}
    done

    for genome in genomes/*; do
        genome=\$(basename \${genome})
        touch annotations/\${genome}.bed
    done
    """
}
