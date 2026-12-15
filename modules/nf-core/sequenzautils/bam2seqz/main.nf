// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQUENZAUTILS_BAM2SEQZ {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        normalbam: Path,
        tumourbam: Path,
        fasta: Path,
        wigfile: Path,
        sequenzautils_bam2seqz_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        seqz: files("*.gz"),
    )

    script:
    def args = sequenzautils_bam2seqz_args ?: ''
    def prefix = output_prefix ?: id
    """
    sequenza-utils \\
        bam2seqz \\
        ${args} \\
        -n ${normalbam} \\
        -t ${tumourbam} \\
        --fasta ${fasta} \\
        -gc ${wigfile} \\
        -o ${prefix}.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.gz
    """
}
