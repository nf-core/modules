// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FARGENE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    // input may be fasta (for genomes or longer contigs) or paired-end fastq (for metagenome), the latter in addition with --meta flag
    record(
        id: String,
        input: List<Path>,
        hmm_model: String,
        fargene_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        txt: file("${prefix}/results_summary.txt"),
        hmm: files("${prefix}/hmmsearchresults/*.out", optional: true),
        hmm_genes: file("${prefix}/hmmsearchresults/retrieved-*.out", optional: true),
        orfs: file("${prefix}/predictedGenes/predicted-orfs.fasta", optional: true),
        orfs_amino: file("${prefix}/predictedGenes/predicted-orfs-amino.fasta", optional: true),
        contigs: file("${prefix}/predictedGenes/retrieved-contigs.fasta", optional: true),
        contigs_pept: file("${prefix}/predictedGenes/retrieved-contigs-peptides.fasta", optional: true),
        filtered: file("${prefix}/predictedGenes/*filtered.fasta", optional: true),
        filtered_pept: file("${prefix}/predictedGenes/*filtered-peptides.fasta", optional: true),
        fragments: file("${prefix}/retrievedFragments/all_retrieved_*.fastq", optional: true),
        trimmed: file("${prefix}/retrievedFragments/trimmedReads/*.fasta", optional: true),
        spades: files("${prefix}/spades_assembly/*", optional: true),
        metagenome: file("${prefix}/tmpdir/*.fasta", optional: true),
        tmp: files("${prefix}/tmpdir/*.out", optional: true),
    )

    script:
    def args = fargene_args ?: ''
    prefix = output_prefix ?: id
    """
    fargene \\
        ${args} \\
        -p ${task.cpus} \\
        -i ${input.join(' ')} \\
        --hmm-model ${hmm_model} \\
        -o ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.log
    mkdir -p ${prefix}/{hmmsearchresults,predictedGenes,retrievedFragments}
    mkdir -p ${prefix}/retrievedFragments/trimmedReads/

    touch ${prefix}/results_summary.txt
    touch ${prefix}/hmmsearchresults/retrieved-${prefix}.out
    touch ${prefix}/hmmsearchresults/${prefix}.out
    touch ${prefix}/predictedGenes/predicted-orfs.fasta
    touch ${prefix}/predictedGenes/predicted-orfs-amino.fasta
    touch ${prefix}/predictedGenes/retrieved-contigs.fasta
    touch ${prefix}/predictedGenes/retrieved-contigs-peptides.fasta
    touch ${prefix}/predictedGenes/${prefix}-filtered.fasta
    touch ${prefix}/predictedGenes/${prefix}-filtered-peptides.fasta
    touch ${prefix}/retrievedFragments/all_retrieved_${prefix}.fastq
    touch ${prefix}/retrievedFragments/trimmedReads/${prefix}.fasta
    """
}
