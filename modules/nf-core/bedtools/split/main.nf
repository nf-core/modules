// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_SPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        count: Integer,
        bedtools_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        beds: files("*.bed"),
    )

    script:
    def args = bedtools_split_args ?: ''
    def prefix = output_prefix ?: id
    """
    bedtools \\
        split \\
        ${args} \\
        -n ${count} \\
        -i ${bed} \\
        -p ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    def create_beds = (1..count)
        .collect { number ->
            def numberString = number < 10 ? "0000${number}" : number < 100 ? "000${number}" : number < 1000 ? "00${number}" : number < 10000 ? "0${number}" : "${number}"
            "    touch ${prefix}.${numberString}.bed"
        }
        .join("\n")
    """
    ${create_beds}
    """
}
