// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPLOCHECK {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
        html: file("*.html"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    haplocheck --raw --out ${prefix} ${vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.raw.txt
    touch ${prefix}.html
    """
}
