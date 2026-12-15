// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NANOLYSE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        fasta: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: file("*.fastq.gz"),
        log: file("*.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    gunzip -c ${fastq} | NanoLyse -r ${fasta} | gzip > ${prefix}.fastq.gz
    mv NanoLyse.log ${prefix}.nanolyse.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fastq.gz
    touch ${prefix}.nanolyse.log
    """
}
