// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYRODIGAL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        output_format: String,
        pyrodigal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        annotations: file("*.${output_format}.gz"),
        fna: file("*.fna.gz"),
        faa: file("*.faa.gz"),
        score: file("*.score.gz"),
    )

    script:
    def args = pyrodigal_args ?: ''
    def prefix = output_prefix ?: id
    """
    pigz -cdf ${fasta} > pigz_fasta.fna

    pyrodigal \\
        -j ${task.cpus} \\
        ${args} \\
        -i pigz_fasta.fna \\
        -f ${output_format} \\
        -o "${prefix}.${output_format}" \\
        -d ${prefix}.fna \\
        -a ${prefix}.faa \\
        -s ${prefix}.score

    pigz -nmf ${prefix}*
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.${output_format}.gz
    echo "" | gzip > ${prefix}.fna.gz
    echo "" | gzip > ${prefix}.faa.gz
    echo "" | gzip > ${prefix}.score.gz
    """
}
