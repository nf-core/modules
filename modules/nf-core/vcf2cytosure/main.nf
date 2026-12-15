// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VCF2CYTOSURE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sv_vcf: Path?,
        coverage_bed: Path?,
        cns: Path?,
        snv_vcf: Path?,
        blacklist_bed: Path?,
        cns_id: String?,
        vcf2cytosure_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cgh: file("*.cgh"),
    )

    script:
    def args = vcf2cytosure_args ?: ''
    def coverage = coverage_bed ? "--coverage ${coverage_bed}" : ''
    def cnvkit = cns ? (coverage_bed ? '' : "--cn ${cns}") : ''
    def snv = snv_vcf ? (coverage_bed ? '' : "--snv ${snv_vcf}") : ''
    def blacklist = blacklist_bed ? "--blacklist ${blacklist_bed}" : ''
    def prefix = output_prefix ?: sv_vcf ? id : "${cns_id}"

    if (cns && coverage_bed || snv_vcf && coverage_bed) {

        error("Coverage_bed input is not compatible with cns and snv")
    }

    """
    vcf2cytosure \\
        --vcf ${sv_vcf?.name ?: ''} \\
        --out ${prefix}.cgh \\
        ${coverage} \\
        ${cnvkit} \\
        ${snv} \\
        ${blacklist} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cgh
    """
}
