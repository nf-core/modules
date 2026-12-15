// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICOUNTMINI_SEGMENT {
    tag "${gtf}"
    label "process_single"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        fai: Path,
        icountmini_segment_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gtf: file("*_seg.gtf"),
        regions: file("*_regions.gtf.gz"),
    )

    script:
    def args = icountmini_segment_args ?: ""
    def prefix = output_prefix ?: gtf.simpleName
    """
    iCount-Mini segment \\
        ${args} \\
        ${gtf} \\
        ${prefix}_seg.gtf \\
        ${fai}

    mv regions.gtf.gz ${prefix}_regions.gtf.gz
    """

    stub:
    def prefix = output_prefix ?: gtf.simpleName
    """
    touch ${prefix}_seg.gtf
    echo "" | gzip > ${prefix}_regions.gtf.gz
    """
}
