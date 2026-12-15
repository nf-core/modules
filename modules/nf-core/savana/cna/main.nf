// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAVANA_CNA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumour: Path,
        tumour_index: Path,
        normal: Path?,
        normal_index: Path?,
        snp_vcf: Path?,
        allele_counts_het_snps: Path?,
        breakpoints: Path?,
        ref: Path,
        ref_index: Path?,
        contigs: Path?,
        blacklist: Path?,
        g1000_vcf: String?,
        savana_cna_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cna: file("${prefix}_segmented_absolute_copy_number.tsv", optional: true),
        ranked_solutions: file("${prefix}_ranked_solutions.tsv", optional: true),
        fitted_purity_ploidy: file("${prefix}_fitted_purity_ploidy.tsv", optional: true),
        segmented_log2r: file("${prefix}_read_counts_*_log2r_segmented.tsv"),
        raw_read_counts: file("${prefix}_raw_read_counts.tsv"),
        binned_ref: file("*kbp_bin_ref_*_${prefix}*.bed"),
        no_fit: file("No_fit_found_PARAMS.tsv", optional: true),
        allele_counts: file("${prefix}_allele_counts_hetSNPs.bed", optional: true),
    )

    script:
    prefix = output_prefix ?: id
    def args = savana_cna_args ?: ""
    def normal_arg = normal ? "--normal ${normal}" : ""
    def contigs_arg = contigs ? "--contigs ${contigs}" : ""
    def allele_arg = snp_vcf
        ? "--snp_vcf ${snp_vcf}"
        : g1000_vcf
            ? "--g1000_vcf ${g1000_vcf}"
            : allele_counts_het_snps ? "--allele_counts_het_snps ${allele_counts_het_snps}" : ""
    def blacklist_arg = blacklist ? "--blacklist ${blacklist}" : ""
    def breakpoints_arg = breakpoints ? "--breakpoints ${breakpoints}" : ""
    """
    savana cna \\
      --tumour ${tumour} \\
      ${normal_arg} \\
      --ref ${ref} \\
      --outdir "./outdir" \\
      --sample ${prefix} \\
      --cna_threads ${task.cpus} \\
      ${contigs_arg} \\
      ${allele_arg} \\
      ${blacklist_arg} \\
      ${breakpoints_arg} \\
      ${args}

    mv ./outdir/* .
    rmdir ./outdir
    """

    stub:
    prefix = output_prefix ?: id
    def norm_mode = normal ? "mnorm" : "self"
    def do_allele = (snp_vcf || g1000_vcf || allele_counts_het_snps)

    """

    printf "bin\tchromosome\tstart\tend\tperc_known_bases\tuse_bin\ttumour_read_count\tnormal_read_count\n" > ${prefix}_raw_read_counts.tsv
    printf "bin\tchromosome\tstart\tend\tperc_known_bases\tuse_bin\tlog2r_copynumber\tseg_id\tseg_log2r_copynumber\n" > ${prefix}_read_counts_${norm_mode}_log2r_segmented.tsv

    touch 10kbp_bin_ref_all_${prefix}.bed

    printf "purity\tploidy\tdistance\trank\n" > ${prefix}_ranked_solutions.tsv
    printf "purity\tploidy\tdistance\trank\n" > ${prefix}_fitted_purity_ploidy.tsv

    if [ "${do_allele}" = "true" ]; then
      printf "chromosome\tstart\tend\tsegment_id\tbin_count\tsum_of_bin_lengths\tweight\tcopyNumber\tminorAlleleCopyNumber\tmeanBAF\tno_hetSNPs\n" > ${prefix}_segmented_absolute_copy_number.tsv
      touch ${prefix}_allele_counts_hetSNPs.bed
    else
      printf "chromosome\tstart\tend\tsegment_id\tbin_count\tsum_of_bin_lengths\tweight\tcopyNumber\n" > ${prefix}_segmented_absolute_copy_number.tsv
    fi
    """
}
