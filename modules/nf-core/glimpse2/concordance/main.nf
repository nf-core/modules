// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE2_CONCORDANCE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        estimate: Path,
        estimate_index: Path,
        truth: Path,
        truth_index: Path,
        freq: Path,
        freq_index: Path,
        samples: Path?,
        groups: Path?,
        region: List<String>,
        bins: String?,
        ac_bins: String?,
        allele_counts: String?,
        min_val_gl: String?,
        min_val_dp: String?,
        glimpse2_concordance_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        errors_cal: file("*.error.cal.txt.gz"),
        errors_grp: file("*.error.grp.txt.gz"),
        errors_spl: file("*.error.spl.txt.gz"),
        rsquare_grp: file("*.rsquare.grp.txt.gz"),
        rsquare_spl: file("*.rsquare.spl.txt.gz"),
        rsquare_per_site: file("*_r2_sites.txt.gz", optional: true),
    )

    script:
    def args = glimpse2_concordance_args ?: ''
    def prefix = output_prefix ?: id
    def samples_cmd = samples ? "--samples ${samples}" : ""
    def groups_cmd = groups ? "--groups ${groups}" : ""
    def bins_cmd = bins ? "--bins ${bins}" : ""
    def ac_bins_cmd = ac_bins ? "--ac-bins ${ac_bins}" : ""
    def ale_ct_cmd = allele_counts ? "--allele-counts ${allele_counts}" : ""
    def min_val_gl_cmd = min_val_gl ? "--min-val-gl ${min_val_gl}" : ""
    def min_val_dp_cmd = min_val_dp ? "--min-val-dp ${min_val_dp}" : ""
    def region_str = region.join('\\n')

    if (((groups ? 1 : 0) + (bins ? 1 : 0) + (ac_bins ? 1 : 0) + (allele_counts ? 1 : 0)) != 1) {
        error("One and only one argument should be selected between groups, bins, ac_bins, allele_counts")
    }

    if (args.contains("--gt-val")) {
        if (min_val_gl || min_val_dp) {
            error("If --gt-val is set, --min-val-gl nor --min-val-dp must be set")
        }
    }

    """
    printf '${region_str}' > regions.txt
    sed 's/\$/ ${freq} ${truth} ${estimate}/' regions.txt > input.txt
    GLIMPSE2_concordance \\
        ${args} \\
        ${samples_cmd} \\
        ${groups_cmd} \\
        ${bins_cmd} \\
        ${ac_bins_cmd} \\
        ${ale_ct_cmd} \\
        ${min_val_gl_cmd} \\
        ${min_val_dp_cmd} \\
        --input input.txt \\
        --thread ${task.cpus} \\
        --output ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    def args = glimpse2_concordance_args ?: ""

    def rsquare_per_site_cmd = args.contains("--out-r2-per-site") ? "echo \"\" | gzip > ${prefix}_r2_sites.txt.gz" : ""

    """
    echo "" | gzip > ${prefix}.error.cal.txt.gz
    echo "" | gzip > ${prefix}.error.grp.txt.gz
    echo "" | gzip > ${prefix}.error.spl.txt.gz
    echo "" | gzip > ${prefix}.rsquare.grp.txt.gz
    echo "" | gzip > ${prefix}.rsquare.spl.txt.gz
    ${rsquare_per_site_cmd}
    """
}
