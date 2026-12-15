// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MERYL_COUNT {
    tag id
    label 'process_high'

    // meryl --version reports a git revision, not the release, so the versions output hard-codes
    // 1.4.1. Update it whenever the conda or container version changes.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        kvalue: Integer,
        meryl_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        meryl_db: files("*.meryl"),
    )

    script:
    def args = meryl_count_args ?: ''
    def prefix = output_prefix ?: id
    def reduced_mem = (task.memory * 0.9).toGiga()
    """
    for READ in ${reads.join(' ')}; do
        meryl count \\
            k=${kvalue} \\
            threads=${task.cpus} \\
            memory=${reduced_mem} \\
            ${args} \\
            \$READ \\
            output ${prefix}.\${READ%.f*}.meryl
    done
    """

    stub:
    def prefix = output_prefix ?: id
    """
    for READ in ${reads.join(' ')}; do
        touch ${prefix}.\${READ%.f*}.meryl
    done
    """
}
