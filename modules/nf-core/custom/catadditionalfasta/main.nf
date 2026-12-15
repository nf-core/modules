// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_CATADDITIONALFASTA {
    tag id

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        add_fasta: Path,
        biotype: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/fasta2gtf.py", checkIfExists: true), 'fasta2gtf.py'

    output:
    record(
        id: id,
        fasta: file("out/${prefix}.fasta"),
        gtf: file("out/${prefix}.gtf"),
    )

    script:
    prefix = output_prefix ?: id
    """
    ./fasta2gtf.py '${add_fasta}' '${fasta}' '${gtf}' '${biotype}' '${prefix}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir out
    touch out/${prefix}.fasta
    touch out/${prefix}.gtf
    """
}
