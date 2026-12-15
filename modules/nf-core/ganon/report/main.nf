// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GANON_REPORT {
    tag id
    label 'process_single'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rep: Path,
        db: Set<Path>,
        ganon_report_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tre: file("*.tre"),
    )

    script:
    def args = ganon_report_args ?: ''
    prefix = output_prefix ?: id

    """
    dbprefix=\$(find -L . -name '*.*ibf' | sed 's/\\.h\\?ibf\$//')

    ganon \\
        report \\
        --input ${rep} \\
        --output-prefix ${prefix} \\
        --db-prefix \${dbprefix%%.*ibf} \\
        ${args}

    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.tre

    """
}
