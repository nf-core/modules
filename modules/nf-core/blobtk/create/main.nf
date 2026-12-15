// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BLOBTK_CREATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        full_table: Path?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        blobdir: file(prefix, type: 'dir'),
    )

    script:
    prefix = output_prefix ?: id

    def full_table_args = full_table ? "--busco ${full_table}" : ""

    """
    blobtk create \\
        --fasta ${fasta} \\
        ${full_table_args} \\
        --out ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/'meta'.json
    touch ${prefix}/gc.json
    touch ${prefix}/identifiers.json
    touch ${prefix}/n.json
    touch ${prefix}/ncount.json
    touch ${prefix}/length.json
    """
}
