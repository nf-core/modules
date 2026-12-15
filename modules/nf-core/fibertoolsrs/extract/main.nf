// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FIBERTOOLSRS_EXTRACT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        extract_type: String,
        fibertoolsrs_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed.gz"),
    )

    script:
    def args = fibertoolsrs_extract_args ?: ''
    def prefix = output_prefix ?: id
    def allowed_types = ['m6a', 'cpg', 'msp', 'nuc', 'all']
    if (!allowed_types.contains(extract_type)) {
        error("Invalid extract_type='${extract_type}'. Allowed: ${allowed_types.join(', ')}")
    }

    """
    ft \\
        extract \\
        ${args} \\
        --threads ${task.cpus} \\
        ${bam} \\
        --${extract_type} \\
        ${prefix}.bed.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.bed.gz
    """
}
