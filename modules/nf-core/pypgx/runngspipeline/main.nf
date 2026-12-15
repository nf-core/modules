// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYPGX_RUNNGSPIPELINE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        coverage: Path?,
        control_stats: Path?,
        resource_bundle: Path,
        pgx_gene: String,
        pypgx_runngspipeline_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file("*pypgx_output/results.zip"),
        cnv_calls: file("*pypgx_output/cnv-calls.zip", optional: true),
        consolidated_variants: file("*pypgx_output/consolidated-variants.zip"),
    )

    script:
    def args = pypgx_runngspipeline_args ?: ""
    def prefix = output_prefix ?: "${id}_${pgx_gene}"
    def depth_coverage = coverage ? "--depth-of-coverage ${coverage}" : ""
    def control_statistics = control_stats ? "--control-statistics ${control_stats}" : ""

    """
    export MPLCONFIGDIR="/tmp/"
    export PYPGX_BUNDLE=${resource_bundle}/

    pypgx run-ngs-pipeline \\
        ${args} \\
        ${pgx_gene} \\
        ${prefix}_pypgx_output/ \\
        --variants ${vcf} \\
        ${depth_coverage} \\
        ${control_statistics}
    """

    stub:
    def prefix = output_prefix ?: "${id}_${pgx_gene}"

    """
    mkdir ${prefix}_pypgx_output
    # zip program unavailable in container
    python -c 'import zipfile; zipfile.ZipFile("${prefix}_pypgx_output/results.zip", "w").close()'
    python -c 'import zipfile; zipfile.ZipFile("${prefix}_pypgx_output/cnv-calls.zip", "w").close()'
    python -c 'import zipfile; zipfile.ZipFile("${prefix}_pypgx_output/consolidated-variants.zip", "w").close()'
    """
}
