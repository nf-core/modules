// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQUENZAUTILS_GCWIGGLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        sequenzautils_gcwiggle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wig: file("*.wig.gz"),
    )

    script:
    def args = sequenzautils_gcwiggle_args ?: ''
    def prefix = output_prefix ?: id
    """
    sequenza-utils \\
        gc_wiggle \\
        ${args} \\
        --fasta ${fasta} \\
        -o ${prefix}.wig.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.wig.gz
    """
}
