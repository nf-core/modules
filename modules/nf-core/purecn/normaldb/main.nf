// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PURECN_NORMALDB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        coverage_files: List<Path>,
        normal_vcf: Path?,
        normal_vcf_tbi: Path?,
        genome: String,
        assay: String,
        purecn_normaldb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rds: file("normalDB*.rds"),
        png: file("interval_weights*.png"),
        bias_rds: file("mapping_bias*.rds", optional: true),
        bias_bed: file("mapping_bias_hq_sites*.bed", optional: true),
        low_cov_bed: file("low_coverage_targets*.bed", optional: true),
    )

    script:
    def args = purecn_normaldb_args ?: ''
    def normal_panel = normal_vcf ? "--normal-panel ${normal_vcf}" : ""
    """
    echo ${coverage_files.join(' ')} | tr ' ' '\\n' > coverages.list
    library_path=\$(Rscript -e 'cat(.libPaths(), sep = "\\n")')
    Rscript "\$library_path"/PureCN/extdata/NormalDB.R --out-dir ./ \\
        --coverage-files coverages.list \\
        --genome ${genome} \\
        --assay ${assay} \\
        ${normal_panel} \\
        ${args}

    """

    stub:

    def args = purecn_normaldb_args ?: ''
    def prefix = output_prefix ?: id
    def mapping_bias = args.contains("--normal-panel") ? "" : "touch mapping_bias_${prefix}_${genome}.rds"
    def mapping_bias_hq_sites = args.contains("--normal-panel") ? "" : "touch mapping_bias_hq_sites_${prefix}_${genome}.bed"
    """
    touch normalDB_${prefix}_${genome}.rds
    ${mapping_bias}
    ${mapping_bias_hq_sites}
    touch interval_weights_${prefix}_${genome}.png
    touch low_coverage_targets_${prefix}_${genome}.bed

    """
}
