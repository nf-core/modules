// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTK_MERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hist: List<Path>,
        ktab: Set<Path>,
        prof: Set<Path>,
        fastk_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hist: file("*.hist", optional: true),
        ktab: files("*.ktab*", hidden: true, optional: true),
        prof: files("*.{prof,pidx}*", hidden: true, optional: true),
    )

    script:
    def args = fastk_merge_args ?: ''
    def prefix = output_prefix ?: id
    """
    Fastmerge \\
        ${args} \\
        -T${task.cpus} \\
        ${prefix} \\
        ${hist.join(' ')}
    """

    stub:
    def args = fastk_merge_args ?: ''
    def prefix = output_prefix ?: id
    def touch_hist = args.contains('-h') ? "touch ${prefix}.hist" : ''
    def touch_ktab = args.contains('-t') ? "touch ${prefix}.ktab .${prefix}.ktab.1" : ''
    """
    ${touch_hist}
    ${touch_ktab}
    """
}
