// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATAQV_ATAQV {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path?,
        peak_file: Path?,
        tss_file: Path?,
        excl_regs_file: Path?,
        autosom_ref_file: Path?,
        organism: String,
        mito_name: String?,
        ataqv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.ataqv.json"),
        problems: file("*.problems", optional: true),
    )

    script:
    def args = ataqv_args ?: ''
    def prefix = output_prefix ?: id
    def mito = mito_name ? "--mitochondrial-reference-name ${mito_name}" : ''

    def peak = peak_file ? "--peak-file ${peak_file}" : ''
    def tss = tss_file ? "--tss-file ${tss_file}" : ''
    def excl_regs = excl_regs_file ? "--excluded-region-file ${excl_regs_file}" : ''
    def autosom_ref = autosom_ref_file ? "--autosomal-reference-file ${autosom_ref_file}" : ''
    """
    ataqv \\
        ${args} \\
        ${mito} \\
        ${peak} \\
        ${tss} \\
        ${excl_regs} \\
        ${autosom_ref} \\
        --metrics-file "${prefix}.ataqv.json" \\
        --threads ${task.cpus} \\
        --name ${prefix} \\
        ${organism} \\
        ${bam}

    """

    stub:
    def prefix = output_prefix ?: id
    def args = ataqv_args ?: ''
    def problems_cmd = args.contains("--log-problematic-reads") ? "touch 1.problems" : ""
    """
    touch ${prefix}.ataqv.json
    ${problems_cmd}

    """
}
