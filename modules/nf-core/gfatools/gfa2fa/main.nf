// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GFATOOLS_GFA2FA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        gfatools_gfa2fa_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta.gz"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    gfatools \\
        gfa2fa \\
        ${gfatools_gfa2fa_args ?: ''} \\
        ${gfa} \\
        | gzip -c > ${prefix}.fasta.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fasta.gz
    """
}
