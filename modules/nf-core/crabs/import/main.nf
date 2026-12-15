// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRABS_IMPORT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        accession2taxid: Path,
        names: Path,
        nodes: Path,
        import_format: String,
        crabs_import_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        crabsdb: file("*.txt")
    )

    script:
    def args           = crabs_import_args ?: ''
    def prefix         = output_prefix ?: id
    def is_compressed  = fasta.name.endsWith(".gz")
    def fasta_name     = fasta.name.replace(".gz", "")
    def import_fmt_cmd = "--import-format ${import_format}"

    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    crabs --import \\
        --input ${fasta_name} \\
        --output ${prefix}.txt \\
        --acc2tax ${accession2taxid} \\
        --names ${names} \\
        --nodes ${nodes} \\
        ${import_fmt_cmd} \\
        ${args}

    rm ${fasta_name}
    """

    stub:
    def prefix       = output_prefix ?: id

    """
    touch ${prefix}.txt
    """
}
