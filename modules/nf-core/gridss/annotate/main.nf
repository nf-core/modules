// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_ANNOTATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        gridss_annotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = gridss_annotate_args ?: ''
    def prefix = output_prefix ?: "${id}.annotated"
    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    mkdir -p ${prefix}_work

    gridss_annotate_vcf_repeatmasker \\
        --output ${prefix}.vcf.gz \\
        --workingdir ${prefix}_work \\
        --threads ${task.cpus} \\
        ${args} \\
        ${vcf}
    """

    stub:
    def prefix = output_prefix ?: "${id}.annotated"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
