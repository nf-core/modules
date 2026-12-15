// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MCRONI {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mcroni_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        fa: files("*.fa", optional: true),
    )

    script:
    def args = mcroni_args ?: ''
    def prefix = output_prefix ?: id
    def is_compressed = fasta.getName().endsWith(".gz") ? true : false
    def fasta_name = fasta.getName().replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    mcroni \\
        ${args} \\
        --output ${prefix} \\
        --fasta ${fasta_name}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}.fa
    """
}
