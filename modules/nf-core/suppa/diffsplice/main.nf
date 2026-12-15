// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUPPA_DIFFSPLICE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        events: Path,
        condition1: String,
        expression1: Path,
        psi1: Path,
        condition2: String,
        expression2: Path,
        psi2: Path,
        method: String,
        local_area: Integer?,
        lower_bound_delta_psi: Float?,
        is_paired: Boolean?,
        gene_correction: Boolean?,
        multi_testing_correction_alpha: Float?,
        save_tpm_events: Boolean?,
        combination_analysis: Boolean?,
        use_median_delta_psi: Boolean?,
        tpm_threshold: Float?,
        nan_tpm_threshold: Float?,
        suppa_diffsplice_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dpsi: file("*.dpsi"),
        psivec: file("*.psivec"),
        tpm_events: file("*.tab", optional: true),
    )

    script:
    def args = suppa_diffsplice_args ?: ''
    def prefix = output_prefix ?: id
    def paired_arg = is_paired ? '--paired' : ''
    def area_arg = local_area ? "--area ${local_area}" : ''
    def lower_bound_delta_psi_arg = lower_bound_delta_psi ? "--lower-bound ${lower_bound_delta_psi}" : ''
    def gene_correction_arg = gene_correction ? '--gene-correction' : ''
    def combination_analysis_arg = combination_analysis ? '--combination' : ''
    def alpha_arg = multi_testing_correction_alpha ? "--alpha ${multi_testing_correction_alpha}" : ''
    def save_tpm_events_arg = save_tpm_events ? '--save_tpm_events' : ''
    def median_delta_psi_arg = use_median_delta_psi ? '--median' : ''
    def tpm_threshold_arg = tpm_threshold ? "--tpm-threshold ${tpm_threshold}" : ''
    def nan_tpm_threshold_arg = nan_tpm_threshold ? "--nan-tpm-threshold ${nan_tpm_threshold}" : ''

    if (!["empirical", "classical"].contains(method)) {
        error("Invalid method: ${method}. Must be one of 'empirical' or 'classical'.")
    }

    """
    suppa.py \\
        diffSplice \\
        --method ${method} \\
        --psi ${psi1} ${psi2} \\
        --tpm ${expression1} ${expression2} \\
        --input ${events} \\
        --output ${prefix} \\
        ${area_arg} \\
        ${lower_bound_delta_psi_arg} \\
        ${paired_arg} \\
        ${gene_correction_arg} \\
        ${combination_analysis_arg} \\
        ${alpha_arg} \\
        ${save_tpm_events_arg} \\
        ${median_delta_psi_arg} \\
        ${tpm_threshold_arg} \\
        ${nan_tpm_threshold_arg} \\
        ${args}
    """

    stub:
    def args = suppa_diffsplice_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.dpsi
    touch ${prefix}.psivec
    """
}
