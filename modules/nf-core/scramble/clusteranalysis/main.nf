// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCRAMBLE_CLUSTERANALYSIS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        clusters: Path,
        fasta: Path?,
        mei_ref: Path?,
        scramble_clusteranalysis_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        meis_tab: file("*_MEIs.txt", optional: true),
        dels_tab: file("*_PredictedDeletions.txt", optional: true),
        vcf: file("*.vcf", optional: true),
    )

    script:
    def args = scramble_clusteranalysis_args ?: ''
    def prefix = output_prefix ?: id

    def scramble_path = workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1
        ? "\$CONDA_PREFIX/share/scramble"
        : "/opt/conda/share/scramble"

    def fasta_name = fasta?.name ?: ''
    def blastdb = args.contains("--eval-dels") ? "makeblastdb -in ${fasta_name} -parse_seqids -title ${fasta_name} -dbtype nucl -out ${fasta_name}" : ""
    def reference = fasta ? "--ref `pwd`/${fasta}" : ""

    // The default file for the MEI reference is a file that's inside the container
    def mei_reference = mei_ref ? "`pwd`${mei_ref}" : "${scramble_path}/resources/MEI_consensus_seqs.fa"

    """
    ${blastdb}

    Rscript --vanilla ${scramble_path}/bin/SCRAMble.R \\
        --install-dir ${scramble_path}/bin \\
        ${args} \\
        --cluster-file `pwd`/${clusters} \\
        ${reference} \\
        --mei-refs ${mei_reference} \\
        --out-name `pwd`/${prefix}
    """

    stub:
    def args = scramble_clusteranalysis_args ?: ''
    def prefix = output_prefix ?: id

    def create_deletions = args.contains("--eval-dels") ? "touch ${prefix}_PredictedDeletions.txt" : ""
    def create_vcf = fasta ? "touch ${prefix}.vcf " : ""
    """
    touch ${prefix}_MEIs.txt
    ${create_deletions}
    ${create_vcf}
    """
}
