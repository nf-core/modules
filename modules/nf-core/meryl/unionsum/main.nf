// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MERYL_UNIONSUM {
    tag id
    label 'process_low'

    // meryl --version reports a git revision, not the release, so the versions output hard-codes
    // 1.4.1. Update it whenever the conda or container version changes.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        meryl_dbs: List<Path>,
        kvalue: Integer,
        meryl_unionsum_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        meryl_db: file("*.unionsum.meryl"),
    )

    script:
    def args = meryl_unionsum_args ?: ''
    def prefix = output_prefix ?: id
    """
    meryl union-sum \\
        k=${kvalue} \\
        threads=${task.cpus} \\
        memory=${task.memory.toGiga()} \\
        ${args} \\
        output ${prefix}.unionsum.meryl \\
        ${meryl_dbs.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.unionsum.meryl
    """
}
