// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANNOTSV_ANNOTSV {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sv_vcf: Path,
        sv_vcf_index: Path?,
        candidate_small_variants: Path?,
        annotations: Path,
        candidate_genes: Path?,
        false_positive_snv: Path?,
        gene_transcripts: Path?,
        annotsv_annotsv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
        unannotated_tsv: file("${prefix}.unannotated.tsv", optional: true),
        vcf: file("*.vcf", optional: true),
    )

    script:
    def args = annotsv_annotsv_args ?: ''
    prefix = output_prefix ?: id

    def cand_genes = candidate_genes ? "-candidateGenesFile ${candidate_genes}" : ""
    def small_variants = candidate_small_variants ? "-candidateSnvIndelFiles ${candidate_small_variants}" : ""
    def fp_snv = false_positive_snv ? "-snvIndelFiles ${false_positive_snv}" : ""
    def transcripts = gene_transcripts ? "-txFile ${gene_transcripts}" : ""

    """
    AnnotSV \\
        -annotationsDir ${annotations} \\
        ${cand_genes} \\
        ${small_variants} \\
        ${fp_snv} \\
        ${transcripts} \\
        -outputFile ${prefix}.tsv \\
        -SVinputFile ${sv_vcf} \\
        ${args}

    # AnnotSV exits 0 without an output directory when the VCF has no records
    if compgen -G "*_AnnotSV/*" > /dev/null; then
        mv *_AnnotSV/* .
    else
        touch ${prefix}.tsv
    fi
    """

    stub:
    def args = annotsv_annotsv_args ?: ''
    prefix = output_prefix ?: id

    def create_vcf = args.contains("-vcf 1") ? "touch ${prefix}.vcf" : ""

    """
    touch ${prefix}.tsv
    touch ${prefix}.unannotated.tsv
    ${create_vcf}
    """
}
