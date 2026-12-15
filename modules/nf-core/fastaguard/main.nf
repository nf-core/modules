// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTAGUARD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fastaguard_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.fastaguard.html"),
        json: file("*.fastaguard.json"),
        tsv: file("*.fastaguard.tsv"),
        mqc: file("*.fastaguard_mqc.json"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = fastaguard_args ?: ''
    """
    fastaguard ${fasta} \
      ${args} \
      --out ${prefix}.fastaguard.html \
      --json ${prefix}.fastaguard.json \
      --tsv ${prefix}.fastaguard.tsv \
      --multiqc ${prefix}.fastaguard_mqc.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fastaguard.html
    touch ${prefix}.fastaguard.json
    touch ${prefix}.fastaguard.tsv
    touch ${prefix}.fastaguard_mqc.json
    """
}
