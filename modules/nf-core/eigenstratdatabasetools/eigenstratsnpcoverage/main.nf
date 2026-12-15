// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EIGENSTRATDATABASETOOLS_EIGENSTRATSNPCOVERAGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        geno: Path,
        snp: Path,
        ind: Path,
        eigenstratdatabasetools_eigenstratsnpcoverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        json: file("*.json"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    eigenstrat_snp_coverage \\
        ${eigenstratdatabasetools_eigenstratsnpcoverage_args ?: ''} \\
        --genoFn ${geno} \\
        --snpFn ${snp} \\
        --indFn ${ind} \\
        --json ${prefix}.json \\
        --Output ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}.json
    """
}
