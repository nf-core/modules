// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GOLEFT_INDEXCOV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        indexes: List<Path>,
        fai: Path,
        goleft_indexcov_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: files("${prefix}/*"),
        ped: file("${prefix}/*ped", optional: true),
        bed: file("${prefix}/*bed.gz", optional: true),
        bed_index: file("${prefix}/*bed.gz.tbi", optional: true),
        roc: file("${prefix}/*roc", optional: true),
        html: files("${prefix}/*html", optional: true),
        png: files("${prefix}/*png", optional: true),
    )

    script:
    def args = goleft_indexcov_args ?: ''
    prefix = output_prefix ?: id
    // indexcov uses BAM files or CRAI
    def input_files = bams.findAll { bam_file -> bam_file.name.endsWith(".bam") }.toList() + indexes.findAll { index_file -> index_file.name.endsWith(".crai") }.toList()
    def extranormalize = input_files.any { input_file -> input_file.name.endsWith(".crai") } ? " --extranormalize " : ""
    """
    goleft indexcov \\
        --fai ${fai}  \\
        --directory ${prefix} \\
        ${extranormalize} \\
        ${args} \\
        ${input_files.join(" ")}

    if [ -f "${prefix}/${prefix}-indexcov.bed.gz" ] ; then
        tabix -p bed ${prefix}/${prefix}-indexcov.bed.gz
    fi
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    echo "" | gzip > ${prefix}/${prefix}-indexcov.bed.gz
    touch ${prefix}/${prefix}-indexcov.bed.gz.tbi
    """
}
