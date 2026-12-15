// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KOFAMSCAN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        profiles: Path,
        ko_list: Path,
        kofamscan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("${prefix}.txt.gz", optional: true),
        tsv: file("${prefix}.tsv.gz", optional: true),
    )

    script:
    def args = kofamscan_args ?: ''
    prefix = output_prefix ?: id
    def extension = args.contains("--format detail-tsv")
        ? "tsv"
        : "txt"
    def is_compressed = fasta.name.endsWith('.gz')
    def fasta_name = is_compressed ? fasta.name.replaceFirst(/\.gz/, '') : fasta.name
    def gunzip = is_compressed ? "gunzip -c ${fasta} > ${fasta_name}" : ''
    def cleanup = is_compressed ? "rm -f ${fasta_name}" : ''
    """
    ${gunzip}

    exec_annotation \\
        -p ${profiles} \\
        -k ${ko_list} \\
        ${args} \\
        --cpu ${task.cpus} \\
        -o ${prefix}.${extension} \\
        ${fasta_name}

    gzip -n ${prefix}.${extension}

    ${cleanup}
    """

    stub:
    def args = kofamscan_args ?: ''
    prefix = output_prefix ?: id
    def extension = args.contains("--format detail-tsv")
        ? "tsv"
        : "txt"
    """
    touch ${prefix}.${extension}
    gzip -n ${prefix}.${extension}
    """
}
