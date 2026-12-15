// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SURVIVOR_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        minsv: Integer,
        maxsv: Integer,
        minnumreads: Integer,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.stats"),
    )

    script:
    def prefix = output_prefix ?: id
    def is_compressed = vcf.getName().endsWith(".gz") ? true : false
    vcf_name = vcf.getName().replace(".gz", "")

    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${vcf} > ${vcf_name}
    fi

    SURVIVOR \\
        stats \\
        ${vcf_name} \\
        ${minsv} \\
        ${maxsv} \\
        ${minnumreads} \\
        ${prefix}.stats

    rm ${vcf_name}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.stats
    """
}
