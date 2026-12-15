// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNAPALIGNER_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        snapaligner_align_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, '?/*'

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai", optional: true),
    )

    script:
    def args = snapaligner_align_args ?: ''
    def prefix = output_prefix ?: id
    def subcmd = single_end ? "single" : "paired"

    """
    INDEX=`dirname \$(find -L ./ -name "OverflowTable*")`
    [ -z "\$INDEX" ] && echo "Snap index files not found" 1>&2 && exit 1

    snap-aligner ${subcmd} \\
        \$INDEX \\
        ${reads.join(' ')} \\
        -o ${prefix}.bam \\
        -t ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.bai
    """
}
