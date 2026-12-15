// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATLAS_SPLITMERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        read_group_settings: Path,
        blacklist: Path?,
        atlas_splitmerge_args: String?
    )

    output:
    record(
        id: id,
        bam: file("*_mergedReads.bam"),
        txt: file("*.txt.gz"),
    )

    script:
    def optional = blacklist ? 'blacklist=${blacklist}' : ''
    def args = atlas_splitmerge_args ?: ''
    """
    atlas \\
        task=splitMerge bam=${bam} \\
        readGroupSettings=${read_group_settings}\\
        ${optional} \\
        ${args}
    """

    stub:
    def prefix = bam.baseName
    """
    touch ${prefix}_mergedReads.bam
    echo "" | gzip > ${prefix}_ignoredReads.txt.gz
    """
}
