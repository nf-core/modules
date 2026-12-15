// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PREPARECOVANDBAF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        read_counts: Path,
        gvcf: Path,
        gvcf_tbi: Path,
        baf_positions: Path,
        gens_preparecovandbaf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cov_gz: file("*.cov.bed.gz"),
        cov_tbi: file("*.cov.bed.gz.tbi"),
        baf_gz: file("*.baf.bed.gz"),
        baf_tbi: file("*.baf.bed.gz.tbi"),
    )

    script:
    def args = gens_preparecovandbaf_args ?: ''
    def prefix = output_prefix ?: id
    """
    generate_cov_and_baf \\
        --coverage ${read_counts} \\
        --gvcf ${gvcf} \\
        --label ${prefix} \\
        --baf_positions ${baf_positions} \\
        --bgzip_tabix_output \\
        ${args} \\
        --outdir .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.cov.bed.gz
    touch ${prefix}.cov.bed.gz.tbi
    echo "" | gzip > ${prefix}.baf.bed.gz
    touch ${prefix}.baf.bed.gz.tbi
    """
}
