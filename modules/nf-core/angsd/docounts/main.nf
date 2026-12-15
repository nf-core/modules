// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANGSD_DOCOUNTS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: List<Path>,
        minqfile: Path?,
        angsd_docounts_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        depth_sample: file("*.depthSample", optional: true),
        depth_global: file("*.depthGlobal", optional: true),
        qs: file("*.qs", optional: true),
        pos: file("*.pos.gz", optional: true),
        counts: file("*.counts.gz", optional: true),
        icounts: file("*.icnts.gz", optional: true),
    )

    script:
    def args = angsd_docounts_args ?: ''
    def prefix = output_prefix ?: id
    def minq = minqfile ? "-minQfile ${minqfile}" : ""
    """
    ls -1 *.bam > bamlist.txt

    angsd \\
        -nThreads ${task.cpus} \\
        -doCounts 1 \\
        ${args} \\
        -bam bamlist.txt \\
        -out ${prefix} \\
        ${minq}
    """

    stub:
    def args = angsd_docounts_args ?: ''
    def prefix = output_prefix ?: id
    def depthSample_cmd = args.contains('-doDepth') ? "touch ${prefix}.depthSample" : ''
    def depthGlobal_cmd = args.contains('-doDepth') ? "touch ${prefix}.depthGlobal" : ''
    def qs_cmd = args.contains('-doQsDist') ? "touch ${prefix}.qs" : ''
    def pos_cmd = args.contains('-dumpCounts') ? "echo | gzip > ${prefix}.pos.gz" : ''
    def counts_cmd = args =~ /-dumpCounts\s+[12345]/ ? "echo | gzip > ${prefix}.counts.gz" : ''
    def icounts_cmd = args.contains('-iCounts') ? "echo | gzip > ${prefix}.icnts.gz" : ''

    """
    ${depthSample_cmd}
    ${depthGlobal_cmd}
    ${qs_cmd}
    ${pos_cmd}
    ${counts_cmd}
    ${icounts_cmd}
    """
}
