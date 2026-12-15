// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FALINT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        falint_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        success_log: file('*.success.log', optional: true),
        error_log: file('*.error.log', optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    def args = falint_args ?: ''
    """
    fa-lint \\
        -threads ${task.cpus} \\
        ${args} \\
        -fasta ${fasta} \\
        > >(tee ${prefix}.success.log >&1) \\
        2> >(tee ${prefix}.error.log >&2) \\
        || echo "Errors from fa-lint printed to ${prefix}.error.log"

    if [ \$(cat ${prefix}.error.log | wc -l) -gt 0 ]; then
        echo "Validation failed..."

        rm ${prefix}.success.log
    else
        echo "Validation successful..."

        rm ${prefix}.error.log
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "Fasta is valid: ${fasta}" \\
        > "${prefix}.success.log"
    """
}
