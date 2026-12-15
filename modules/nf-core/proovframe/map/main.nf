// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PROOVFRAME_MAP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        faa: Path?,
        db: Path?,
        proovframe_map_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = proovframe_map_args ?: ''
    def prefix = output_prefix ?: id
    def db_type = db ? "--db ${db}" : (faa ? "--aa ${faa}" : "")

    """
    proovframe \\
        map \\
        ${args} \\
        --threads ${task.cpus} \\
        ${db_type} \\
        -o ${prefix}.tsv \\
        ${fasta}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
