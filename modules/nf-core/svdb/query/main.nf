// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVDB_QUERY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        in_occs: List<String>?,
        in_frqs: List<String>?,
        out_occs: List<String>?,
        out_frqs: List<String>?,
        vcf_dbs: List<Path>?,
        bedpe_dbs: List<Path>?,
        svdb_query_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_query.vcf"),
    )

    script:
    def args = svdb_query_args ?: ''
    def prefix = output_prefix ?: id
    def in_occ = ""
    def in_frq = ""
    def out_occ = ""
    def out_frq = ""
    def dbs_argument = vcf_dbs ? "--db ${vcf_dbs.join(',')}" : ''
    def bedpeds_argument = bedpe_dbs ? "--bedpedb ${bedpe_dbs.join(',')}" : ''
    if (in_occs) {
        in_occ = "--in_occ ${in_occs.join(',')}"
    }
    if (in_frqs) {
        in_frq = "--in_frq ${in_frqs.join(',')}"
    }
    if (out_occs) {
        out_occ = "--out_occ ${out_occs.join(',')}"
    }
    if (out_frqs) {
        out_frq = "--out_frq ${out_frqs.join(',')}"
    }
    if (vcf_dbs && bedpe_dbs) {
        error("bedpedb input is not compatible with db inputs")
    }
    """
    svdb \\
        --query \\
        ${in_occ} \\
        ${in_frq} \\
        ${out_occ} \\
        ${out_frq} \\
        ${args} \\
        ${dbs_argument} \\
        ${bedpeds_argument} \\
        --query_vcf ${vcf} \\
        --prefix ${prefix}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_query.vcf

    """
}
