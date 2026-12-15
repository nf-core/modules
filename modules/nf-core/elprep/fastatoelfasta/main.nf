// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ELPREP_FASTATOELFASTA {
    tag id
    label 'process_low'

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
        elfasta: file("*.elfasta"),
        log: file("logs/elprep/elprep*"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    elprep fasta-to-elfasta \\
        ${fasta} \\
        ${prefix}.elfasta \\
        --log-path ./
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir -p logs/elprep

    touch ${prefix}.elfasta
    touch logs/elprep/elprep-\$(date +%Y-%m-%dT%H:%M:%S%z).log
    """
}
