// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARLOCIRAPTOR_FILTERFDR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        events: String,
        fdr: String,
        varlociraptor_filterfdr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bcf: file("*.bcf"),
    )

    script:
    def args = varlociraptor_filterfdr_args ?: ''
    def prefix = output_prefix ?: "${id}.fdr-controlled"
    def mode = args.contains("--mode global-smart") ? "global-smart" : "local-smart"
    def args_corrected = args.replace('--mode global-smart', '').replace('--mode local-smart', '').trim()
    """
    varlociraptor filter-calls control-fdr \\
        --mode ${mode} \\
        ${vcf} \\
        --events ${events} \\
        --fdr ${fdr} \\
        ${args_corrected} \\
        > ${prefix}.bcf
    """

    stub:
    def prefix = output_prefix ?: "${id}.fdr-controlled"
    """
    touch ${prefix}.bcf
    """
}
