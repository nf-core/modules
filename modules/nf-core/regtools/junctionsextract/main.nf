// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REGTOOLS_JUNCTIONSEXTRACT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        strand_specificity: String?,
        regtools_junctionsextract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        junc: file("*.junc"),
    )

    script:
    def args = regtools_junctionsextract_args ?: ''
    def prefix = output_prefix ?: id
    def strand = strand_specificity ?: 'XS'
    """
    regtools junctions extract \\
        ${args} \\
        -s ${strand} \\
        -o ${prefix}.junc \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.junc
    """
}
