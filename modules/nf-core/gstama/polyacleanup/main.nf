// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GSTAMA_POLYACLEANUP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gstama_polyacleanup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}.fa.gz"),
        report: file("${prefix}_polya_flnc_report.txt.gz"),
        tails: file("${prefix}_tails.fa.gz"),
    )

    script:
    def args = gstama_polyacleanup_args ?: ''
    prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fasta" || "${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    tama_flnc_polya_cleanup.py \\
        -f ${fasta} \\
        -p ${prefix} \\
        ${args}

    gzip ${prefix}.fa
    gzip ${prefix}_polya_flnc_report.txt
    gzip ${prefix}_tails.fa
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fa.gz
    echo "" | gzip > ${prefix}_polya_flnc_report.txt.gz
    echo "" | gzip > ${prefix}_tails.fa.gz
    """
}
