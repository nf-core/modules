// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PURECN_RUN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        coverage: Path,
        vcf: Path?,
        normal_db: Path?,
        mapping_bias: Path?,
        genome: String,
        purecn_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: files("*.pdf"),
        local_optima_pdf: file("*_local_optima.pdf"),
        seg: file("*_dnacopy.seg"),
        csv: file("${prefix}.csv"),
        genes_csv: file("*_genes.csv", optional: true),
        amplification_pvalues_csv: file("*_amplification_pvalues.csv", optional: true),
        vcf_gz: file("*.vcf.gz", optional: true),
        variants_csv: file("*_variants.csv", optional: true),
        loh_csv: file("*_loh.csv", optional: true),
        chr_pdf: file("*_chromosomes.pdf", optional: true),
        segmentation_pdf: file("*_segmentation.pdf", optional: true),
        multisample_seg: file("*_multisample.seg", optional: true),
        log: file("*.log", optional: true),
    )

    script:
    def args = purecn_run_args ?: ''
    prefix = output_prefix ?: id
    def vcf_opt = vcf ? "--vcf ${vcf}" : ''
    def mapping_bias_opt = mapping_bias ? "--mapping-bias-file ${mapping_bias}" : ''
    def normaldb_opt = normal_db ? "--normaldb ${normal_db}" : ''
    """
    library_path=\$(Rscript -e 'cat(.libPaths(), sep = "\\n")')
    Rscript "\$library_path"/PureCN/extdata/PureCN.R \\
        --out ./ \\
        --tumor ${coverage} \\
        --sampleid ${prefix} \\
        --intervals ${intervals} \\
        --genome ${genome} \\
        --parallel \\
        --cores ${task.cpus} \\
        ${normaldb_opt} \\
        ${mapping_bias_opt} \\
        ${vcf_opt} \\
        ${args}

    """

    stub:
    def _args = purecn_run_args ?: ''
    prefix = output_prefix ?: id
    """
    touch ${prefix}.pdf
    touch ${prefix}_local_optima.pdf
    touch ${prefix}_dnacopy.seg
    touch ${prefix}.csv

    """
}
