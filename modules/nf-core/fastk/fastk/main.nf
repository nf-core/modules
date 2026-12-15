// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTK_FASTK {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fastk_fastk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hist: file("*.hist"),
        log: file("*.log"),
        ktab: files("*.ktab*", hidden: true, optional: true),
        prof: files("*.{prof,pidx}*", hidden: true, optional: true),
    )

    script:
    def args = fastk_fastk_args ?: ''
    def prefix = output_prefix ?: id
    """
    FastK \\
        ${args} \\
        -T${task.cpus} \\
        -M${task.memory.toGiga()} \\
        -N${prefix} \\
        ${reads.join(' ')} \\
        1>${prefix}.fastK.log 2>&1

    find . -name '*.ktab*' -exec chmod a+r {} \\;
    """

    stub:
    def args = fastk_fastk_args ?: ''
    def prefix = output_prefix ?: id
    def touch_ktab = args.contains('-t') ? "touch ${prefix}.ktab .${prefix}.ktab.1" : ''
    def touch_prof = args.contains('-p') ? "touch ${prefix}.prof .${prefix}.pidx.1" : ''
    """
    touch ${prefix}.hist
    ${touch_ktab}
    ${touch_prof}

    echo \\
    "FastK \\
        ${args} \\
        -T${task.cpus} \\
        -M${task.memory.toGiga()} \\
        -N${prefix}_fk \\
        ${reads.join(' ')}" 1>${prefix}.fastK.log 2>&1
    """
}
