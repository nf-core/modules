// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COPTR_INDEX {
    tag '$indexfasta'
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        indexfasta: Set<Path>,
        coptr_index_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs indexfasta, 'fastafolder/*'

    output:
    record(
        id: id,
        index_dir: file("bowtie2", type: 'dir'),
    )

    script:
    def args = coptr_index_args ?: ''
    def prefix = output_prefix ?: id

    """
    mkdir bowtie2
    coptr \
        index \
        ${args} \
        --bt2-threads ${task.cpus} \
        fastafolder \
        bowtie2/${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir bowtie2
    touch bowtie2/${prefix}.{1..4}.bt2
    touch bowtie2/${prefix}.rev.{1,2}.bt2
    touch bowtie2/${prefix}.genomes
    """
}
