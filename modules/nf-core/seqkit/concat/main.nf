// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQKIT_CONCAT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        seqkit_concat_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs input, 'in/*'

    output:
    record(
        id: id,
        fastx: file("*.{fasta,fastq,fa,fq,fas,fna,faa}"),
    )

    script:
    def args = seqkit_concat_args ?: ""
    def prefix = output_prefix ?: id
    def file_type = input[0].getExtension()
    """
    seqkit \\
        concat \\
        --threads ${task.cpus} \\
        ${args} \\
        in/* > ${prefix}.${file_type}
    """

    stub:
    def args = seqkit_concat_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.fasta
    """
}
