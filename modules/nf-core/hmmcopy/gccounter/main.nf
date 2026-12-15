// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMCOPY_GCCOUNTER {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        hmmcopy_gccounter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wig: file("*.wig"),
    )

    script:
    def args = hmmcopy_gccounter_args ?: ''
    def prefix = output_prefix ?: "${id}_gc"
    """
    gcCounter \
        ${args} \
        ${fasta} > ${prefix}.wig
    """

    stub:
    def prefix = output_prefix ?: "${id}_gc"
    """
    touch ${prefix}.wig
    """
}
