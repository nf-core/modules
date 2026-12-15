// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ISOSEQ_TAG {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        design: String,
        isoseq_tag_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.flt.bam"),
        pbi: file("*.flt.bam.pbi"),
    )

    script:
    def args = isoseq_tag_args ?: ''
    def prefix = output_prefix ?: id
    if (!(design ==~ /^(?:\d{1,2}[UBGX]-)+T$|^(?:\d{1,2}[UBGX]-)+T(?:-\d{1,2}[UBGX])+$|^T(?:-\d{1,2}[UBGX])+$/)) {
        error("Invalid UMI/barcode design. Check https://isoseq.how/umi/umi-barcode-design.html for how to specify the design")
    }
    """
    isoseq \\
        tag \\
        -j ${task.cpus} \\
        --design ${design} \\
        ${bam} \\
        ${prefix}.flt.bam \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.flt.bam
    touch ${prefix}.flt.bam.pbi
    """
}
