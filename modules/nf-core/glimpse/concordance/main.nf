// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE_CONCORDANCE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        estimate: Path,
        estimate_index: Path,
        freq: Path,
        freq_index: Path,
        truth: Path,
        truth_index: Path,
        region: String,
        min_prob: String?,
        min_dp: String?,
        bins: String?,
        glimpse_concordance_args: String?,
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
    )

    script:
    def args = glimpse_concordance_args ?: ''
    def prefix = output_prefix ?: id
    def min_prob_cmd = min_prob ? "--minPROB ${min_prob}" : "--minPROB 0.9999"
    def min_dp_cmd = min_dp ? "--minDP ${min_dp}" : "--minDP 8"
    def bins_cmd = bins ? "--bins ${bins}" : "--bins 0.00000 0.00100 0.00200 0.00500 0.01000 0.05000 0.10000 0.20000 0.50000"
    """
    echo ${region} ${freq} ${truth} ${estimate} > input.txt
    GLIMPSE_concordance \\
        ${args} \\
        --input input.txt \\
        --thread ${task.cpus} \\
        --output ${prefix} \\
        ${min_prob_cmd} \\
        ${min_dp_cmd} \\
        ${bins_cmd}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.error.cal.txt.gz
    echo "" | gzip > ${prefix}.error.grp.txt.gz
    echo "" | gzip > ${prefix}.error.spl.txt.gz
    echo "" | gzip > ${prefix}.rsquare.grp.txt.gz
    echo "" | gzip > ${prefix}.rsquare.spl.txt.gz
    """
}
