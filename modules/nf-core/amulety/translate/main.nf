// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMULETY_TRANSLATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv: Path,
        reference_igblast: Path,
        amulety_translate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        repertoire_translated: file("*_translated.tsv"),
    )

    script:
    def args = amulety_translate_args ?: ''
    def prefix = output_prefix ?: id
    """
    export IGDATA=${reference_igblast}
    amulety \\
    translate-igblast \\
    --nproc ${task.cpus} \\
    ${args} \\
    --input-file ${tsv} \\
    --output-dir . \\
    --reference-dir ${reference_igblast}

    mv *_translated.tsv ${prefix}_translated.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_translated.tsv
    """
}
