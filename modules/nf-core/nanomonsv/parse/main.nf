// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NANOMONSV_PARSE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        nanomonsv_parse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        insertions: file("${prefix}.insertion.sorted.bed.gz"),
        insertions_index: file("${prefix}.insertion.sorted.bed.gz.tbi"),
        deletions: file("${prefix}.deletion.sorted.bed.gz"),
        deletions_index: file("${prefix}.deletion.sorted.bed.gz.tbi"),
        rearrangements: file("${prefix}.rearrangement.sorted.bedpe.gz"),
        rearrangements_index: file("${prefix}.rearrangement.sorted.bedpe.gz.tbi"),
        bp_info: file("${prefix}.bp_info.sorted.bed.gz"),
        bp_info_index: file("${prefix}.bp_info.sorted.bed.gz.tbi"),
    )

    script:
    prefix = output_prefix ?: id
    def args = nanomonsv_parse_args ?: ''

    """
    nanomonsv parse \\
        ${args} \\
        ${bam} \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.insertion.sorted.bed.gz
    touch ${prefix}.insertion.sorted.bed.gz.tbi
    echo "" | gzip > ${prefix}.deletion.sorted.bed.gz
    touch ${prefix}.deletion.sorted.bed.gz.tbi
    echo "" | gzip > ${prefix}.rearrangement.sorted.bedpe.gz
    touch ${prefix}.rearrangement.sorted.bedpe.gz.tbi
    echo "" | gzip > ${prefix}.bp_info.sorted.bed.gz
    touch ${prefix}.bp_info.sorted.bed.gz.tbi
    """
}
