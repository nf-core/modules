// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCFTOOLS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    // Owing to the nature of vcftools we here provide solutions to working with optional bed files and optional
    // alternative variant files, for use with the 'diff' suite of tools.
    // Other optional input files can be utilised in a similar way to below but we do not exhaustively iterate through all
    // possible options. Instead we leave that to the user.
    record(
        id: String,
        variant_file: Path,
        bed: Path?,
        diff_variant_file: Path?,
        vcftools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf", optional: true),
        bcf: file("*.bcf", optional: true),
        frq: file("*.frq", optional: true),
        frq_count: file("*.frq.count", optional: true),
        idepth: file("*.idepth", optional: true),
        ldepth: file("*.ldepth", optional: true),
        ldepth_mean: file("*.ldepth.mean", optional: true),
        gdepth: file("*.gdepth", optional: true),
        hap_ld: files("*.hap.ld", optional: true),
        geno_ld: files("*.geno.ld", optional: true),
        geno_chisq: file("*.geno.chisq", optional: true),
        list_hap_ld: file("*.list.hap.ld", optional: true),
        list_geno_ld: file("*.list.geno.ld", optional: true),
        interchrom_hap_ld: file("*.interchrom.hap.ld", optional: true),
        interchrom_geno_ld: file("*.interchrom.geno.ld", optional: true),
        tstv: file("*.TsTv", optional: true),
        tstv_summary: file("*.TsTv.summary", optional: true),
        tstv_count: file("*.TsTv.count", optional: true),
        tstv_qual: file("*.TsTv.qual", optional: true),
        filter_summary: file("*.FILTER.summary", optional: true),
        sites_pi: file("*.sites.pi", optional: true),
        windowed_pi: file("*.windowed.pi", optional: true),
        weir_fst: file("*.weir.fst", optional: true),
        heterozygosity: file("*.het", optional: true),
        hwe: file("*.hwe", optional: true),
        tajima_d: file("*.Tajima.D", optional: true),
        freq_burden: file("*.ifreqburden", optional: true),
        lroh: file("*.LROH", optional: true),
        relatedness: file("*.relatedness", optional: true),
        relatedness2: file("*.relatedness2", optional: true),
        lqual: file("*.lqual", optional: true),
        missing_individual: file("*.imiss", optional: true),
        missing_site: file("*.lmiss", optional: true),
        snp_density: file("*.snpden", optional: true),
        kept_sites: file("*.kept.sites", optional: true),
        removed_sites: file("*.removed.sites", optional: true),
        singeltons: file("*.singletons", optional: true),
        indel_hist: file("*.indel.hist", optional: true),
        hapcount: file("*.hapcount", optional: true),
        mendel: file("*.mendel", optional: true),
        format: file("*.FORMAT", optional: true),
        info: file("*.INFO", optional: true),
        genotypes_matrix: file("*.012", optional: true),
        genotypes_matrix_individual: file("*.012.indv", optional: true),
        genotypes_matrix_position: file("*.012.pos", optional: true),
        impute_hap: file("*.impute.hap", optional: true),
        impute_hap_legend: file("*.impute.hap.legend", optional: true),
        impute_hap_indv: file("*.impute.hap.indv", optional: true),
        ldhat_sites: file("*.ldhat.sites", optional: true),
        ldhat_locs: file("*.ldhat.locs", optional: true),
        beagle_gl: file("*.BEAGLE.GL", optional: true),
        beagle_pl: file("*.BEAGLE.PL", optional: true),
        ped: file("*.ped", optional: true),
        map_: file("*.map", optional: true),
        tped: file("*.tped", optional: true),
        tfam: file("*.tfam", optional: true),
        diff_sites_in_files: file("*.diff.sites_in_files", optional: true),
        diff_indv_in_files: file("*.diff.indv_in_files", optional: true),
        diff_sites: file("*.diff.sites", optional: true),
        diff_indv: file("*.diff.indv", optional: true),
        diff_discd_matrix: file("*.diff.discordance.matrix", optional: true),
        diff_switch_error: file("*.diff.switch", optional: true),
    )

    script:
    def args = vcftools_args ?: ''
    def prefix = output_prefix ?: id
    def args_list = args.tokenize()

    def bed_arg = (args.contains('--bed'))
        ? "--bed ${bed}"
        : (args.contains('--exclude-bed'))
            ? "--exclude-bed ${bed}"
            : (args.contains('--hapcount'))
                ? "--hapcount ${bed}"
                : (args.contains('--positions'))
                    ? "--positions ${bed}"
                    : (args.contains('--exclude-positions')) ? "--exclude-positions ${bed}" : ''
    args_list = args_list.findAll { arg -> !arg.contains('--bed') }.toList()
    args_list = args_list.findAll { arg -> !arg.contains('--exclude-bed') }.toList()
    args_list = args_list.findAll { arg -> !arg.contains('--hapcount') }.toList()
    args_list = args_list.findAll { arg -> !arg.contains('--positions') }.toList()
    args_list = args_list.findAll { arg -> !arg.contains('--exclude-positions') }.toList()

    def diff_variant_arg = (args.contains('--diff'))
        ? "--diff ${diff_variant_file}"
        : (args.contains('--gzdiff'))
            ? "--gzdiff ${diff_variant_file}"
            : (args.contains('--diff-bcf')) ? "--diff-bcf ${diff_variant_file}" : ''
    args_list = args_list.findAll { arg -> !arg.contains('--diff') }.toList()
    args_list = args_list.findAll { arg -> !arg.contains('--gzdiff') }.toList()
    args_list = args_list.findAll { arg -> !arg.contains('--diff-bcf') }.toList()

    def input_file = ("${variant_file}".endsWith(".vcf"))
        ? "--vcf ${variant_file}"
        : ("${variant_file}".endsWith(".vcf.gz"))
            ? "--gzvcf ${variant_file}"
            : ("${variant_file}".endsWith(".bcf")) ? "--bcf ${variant_file}" : ''

    """
    vcftools \\
        ${input_file} \\
        --out ${prefix} \\
        ${args_list.join(' ')} \\
        ${bed_arg} \\
        ${diff_variant_arg}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf
    touch ${prefix}.bcf
    touch ${prefix}.frq
    touch ${prefix}.frq.count
    touch ${prefix}.idepth
    touch ${prefix}.ldepth
    touch ${prefix}.ldepth.mean
    touch ${prefix}.gdepth
    touch ${prefix}.hap.ld
    touch ${prefix}.geno.ld
    touch ${prefix}.geno.chisq
    touch ${prefix}.list.hap.ld
    touch ${prefix}.list.geno.ld
    touch ${prefix}.interchrom.hap.ld
    touch ${prefix}.interchrom.geno.ld
    touch ${prefix}.TsTv
    touch ${prefix}.TsTv.summary
    touch ${prefix}.TsTv.count
    touch ${prefix}.TsTv.qual
    touch ${prefix}.FILTER.summary
    touch ${prefix}.sites.pi
    touch ${prefix}.windowed.pi
    touch ${prefix}.weir.fst
    touch ${prefix}.het
    touch ${prefix}.hwe
    touch ${prefix}.Tajima.D
    touch ${prefix}.ifreqburden
    touch ${prefix}.LROH
    touch ${prefix}.relatedness
    touch ${prefix}.relatedness2
    touch ${prefix}.lqual
    touch ${prefix}.imiss
    touch ${prefix}.lmiss
    touch ${prefix}.snpden
    touch ${prefix}.kept.sites
    touch ${prefix}.removed.sites
    touch ${prefix}.singletons
    touch ${prefix}.indel.hist
    touch ${prefix}.hapcount
    touch ${prefix}.mendel
    touch ${prefix}.FORMAT
    touch ${prefix}.INFO
    touch ${prefix}.012
    touch ${prefix}.012.indv
    touch ${prefix}.012.pos
    touch ${prefix}.impute.hap
    touch ${prefix}.impute.hap.legend
    touch ${prefix}.impute.hap.indv
    touch ${prefix}.ldhat.sites
    touch ${prefix}.ldhat.locs
    touch ${prefix}.BEAGLE.GL
    touch ${prefix}.BEAGLE.PL
    touch ${prefix}.ped
    touch ${prefix}.map
    touch ${prefix}.tped
    touch ${prefix}.tfam
    touch ${prefix}.diff.sites_in_files
    touch ${prefix}.diff.indv_in_files
    touch ${prefix}.diff.sites
    touch ${prefix}.diff.indv
    touch ${prefix}.diff.discordance.matrix
    touch ${prefix}.diff.switch
    """
}
