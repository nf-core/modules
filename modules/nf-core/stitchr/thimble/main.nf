// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STITCHR_THIMBLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tcr_table: Path,
        alt_codon_usage: Path?,
        allele_preferences: Path?,
        species: String,
        stitchr_data: Path,
        stitchr_thimble_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs stitchr_data, 'Data'

    output:
    record(
        id: id,
        thimble: file("${prefix}_stitchr.tsv"),
    )

    script:
    def args = stitchr_thimble_args ?: ''
    prefix = output_prefix ?: id
    // optional files:
    def codon_usage = alt_codon_usage ? "-cu ${alt_codon_usage}" : ""
    def allele_preference = allele_preferences ? "-p ${allele_preferences}" : ""
    """
    # resolve the "Data" package import to the IMGT reference staged by stitchrdl, otherwise not readable (root issues)
    export PYTHONPATH="\$PWD\${PYTHONPATH:+:\$PYTHONPATH}"

    thimble \\
        ${args} \\
        -in ${tcr_table} \\
        -o ${prefix}_stitchr.tsv \\
        ${codon_usage} \\
        ${allele_preference} \\
        -s ${species.toUpperCase()}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_stitchr.tsv
    """
}
