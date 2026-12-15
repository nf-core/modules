// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GT_GFF3VALIDATOR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff3: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        success_log: file('*.success.log', optional: true),
        error_log: file('*.error.log', optional: true)
    )

    script:
    def prefix = output_prefix ?: id
    """
    gt \\
        gff3validator \\
        ${gff3} \\
        > ${prefix}.stdout \\
        2>| >(tee "${prefix}.stderr" >&2) \\
        || echo "Errors from gt-gff3validator printed to ${prefix}.error.log"

    if grep -q "input is valid GFF3" "${prefix}.stdout"; then
        echo "Validation successful..."
        # emit stdout to the success output channel
        mv \\
            ${prefix}.stdout \\
            ${prefix}.success.log
    else
        echo "Validation failed..."
        # emit stderr to the error output channel
        mv \\
            ${prefix}.stderr \\
            ${prefix}.error.log
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.success.log
    touch ${prefix}.error.log
    """
}
