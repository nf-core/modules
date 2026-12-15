// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UCSC_GTFTOGENEPRED {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        ucsc_gtftogenepred_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genepred: file("*.genepred"),
        refflat: file("*.refflat", optional: true),
    )

    script:
    def args = ucsc_gtftogenepred_args ?: ''
    def gen_refflat = args.contains("-genePredExt") && args.contains("-geneNameAsName2") ? "true" : "false"
    def prefix = output_prefix ?: id
    """
    gtfToGenePred \\
        ${args} \\
        ${gtf}  \\
        ${prefix}.genepred

    if [ "${gen_refflat}" == "true" ] ; then
        awk 'BEGIN { OFS="\\t"} {print \$12, \$1, \$2, \$3, \$4, \$5, \$6, \$7, \$8, \$9, \$10}' ${prefix}.genepred > ${prefix}.refflat
    fi

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.genepred
    touch ${prefix}.refflat

    """
}
