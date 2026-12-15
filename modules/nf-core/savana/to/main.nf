// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAVANA_TO {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumour: Path,
        tumour_index: Path,
        snp_vcf: Path?,
        allele_counts_het_snps: Path?,
        breakpoints: Path?,
        ref: Path,
        ref_index: Path?,
        contigs: Path?,
        blacklist: Path?,
        g1000_vcf: String?,
        savana_to_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sv_breakpoints_vcf: file("${prefix}.sv_breakpoints.vcf"), // savana run
        sv_breakpoints_bedpe: file("${prefix}.sv_breakpoints.bedpe"), // savana run
        sv_breakpoints_read_support: file("${prefix}.sv_breakpoints_read_support.tsv"), // savana run
        inserted_sequences: file("${prefix}.inserted_sequences.fa"), // savana run
        classified_vcf: file("${prefix}.classified.vcf"), // savana classify
        somatic_vcf: file("${prefix}.classified.somatic.vcf", optional: true), // savana classify
        somatic_bedpe: file("${prefix}.classified.somatic.bedpe", optional: true), // savana classify
        germline_vcf: file("${prefix}.classified.germline.vcf", optional: true), // savana classify
        legacy_vcfs: files("${prefix}.classified.{strict,lenient}.vcf", optional: true), // savana classify
        cna_rescue_vcfs: files("${prefix}.classified*.cna_rescue.vcf", optional: true),
        labelled_vcf: file("${prefix}.somatic.labelled.vcf", optional: true), // savana evaluate
        evaluation_stats: file("${prefix}.somatic.evaluation.stats", optional: true), // savana evaluate
        allele_counts: file("${prefix}_allele_counts_hetSNPs.bed", optional: true),
        raw_read_counts: file("${prefix}_raw_read_counts.tsv", optional: true),
        segmented_log2r: file("${prefix}_read_counts_*_log2r_segmented.tsv", optional: true),
        ranked_solutions: file("${prefix}_ranked_solutions.tsv", optional: true),
        fitted_purity_ploidy: file("${prefix}_fitted_purity_ploidy.tsv", optional: true),
        cna: file("${prefix}_segmented_absolute_copy_number.tsv", optional: true),
        binned_ref: file("*kbp_bin_ref_*_${prefix}*.bed", optional: true),
        no_fit: file("No_fit_found_PARAMS.tsv", optional: true),
    )

    script:
    def args = savana_to_args ?: ''
    prefix = output_prefix ?: id
    def contigs_arg = contigs ? "--contigs ${contigs}" : ""
    def allele_arg = snp_vcf
        ? "--snp_vcf ${snp_vcf}"
        : g1000_vcf
            ? "--g1000_vcf ${g1000_vcf}"
            : allele_counts_het_snps ? "--allele_counts_het_snps ${allele_counts_het_snps}" : ""
    def blacklist_arg = blacklist ? "--blacklist ${blacklist}" : ""
    def ref_index_arg = ref_index ? "--ref_index ${ref_index}" : ""
    def breakpoints_arg = breakpoints ? "--breakpoints ${breakpoints}" : ""

    """
    savana to \\
        --tumour ${tumour} \\
        --ref ${ref} \\
        ${ref_index_arg} \\
        --outdir "./outdir" \\
        --sample ${prefix} \\
        --threads ${task.cpus} \\
        --cna_threads ${task.cpus} \\
        ${contigs_arg} \\
        ${blacklist_arg} \\
        ${allele_arg} \\
        ${breakpoints_arg} \\
        ${args}

    mv ./outdir/* .
    rmdir ./outdir
    """

    stub:
    prefix = output_prefix ?: id
    def cna_outputs = snp_vcf || g1000_vcf || allele_counts_het_snps
        ? """
    touch ${prefix}_raw_read_counts.tsv
    touch ${prefix}_read_counts_self_log2r_segmented.tsv
    touch ${prefix}_ranked_solutions.tsv
    touch ${prefix}_fitted_purity_ploidy.tsv
    touch ${prefix}_segmented_absolute_copy_number.tsv
    touch ${prefix}_allele_counts_hetSNPs.bed
    touch 10kbp_bin_ref_all_${prefix}_with_SV_breakpoints.bed
    """
        : ""

    """
    touch ${prefix}.sv_breakpoints.vcf
    touch ${prefix}.sv_breakpoints.bedpe
    touch ${prefix}.sv_breakpoints_read_support.tsv
    touch ${prefix}.inserted_sequences.fa
    touch ${prefix}.classified.vcf
    touch ${prefix}.classified.somatic.vcf
    touch ${prefix}.classified.somatic.bedpe
    touch ${prefix}.classified.strict.vcf
    touch ${prefix}.classified.lenient.vcf
    ${cna_outputs}
    """
}
