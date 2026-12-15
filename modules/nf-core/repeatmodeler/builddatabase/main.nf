// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REPEATMODELER_BUILDDATABASE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: files("${prefix}.*"),
    )

    script:
    prefix = output_prefix ?: id
    """
    BuildDatabase \\
        -name ${prefix} \\
        ${fasta}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.nhr
    touch ${prefix}.nin
    touch ${prefix}.njs
    touch ${prefix}.nnd
    touch ${prefix}.nni
    touch ${prefix}.nog
    touch ${prefix}.nsq
    touch ${prefix}.translation
    """
}
