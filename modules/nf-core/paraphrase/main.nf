// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARAPHRASE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jsons: List<Path>,
        yaml: Path?,
        samples: List<String>,
        tsv_output: Boolean,
        paraphrase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json", optional: true),
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = paraphrase_args ?: ''
    def prefix = output_prefix ?: id
    def rules = yaml ? "--rules ${yaml}" : ''
    def output_format = tsv_output ? 'tsv' : 'json'
    """
    paraphrase \
        ${args} \
        --input ${jsons.join(' --input ')} \
        --sample ${samples.join(' --sample ')} \
        --output-format=${output_format} \
        ${rules} \
        > ${prefix}.${output_format}
    """

    stub:
    def args = paraphrase_args ?: ''
    def prefix = output_prefix ?: id
    def output_format = tsv_output ? 'tsv' : 'json'
    """
    echo ${args}

    touch ${prefix}.${output_format}
    """
}
