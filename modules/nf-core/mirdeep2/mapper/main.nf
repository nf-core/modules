// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRDEEP2_MAPPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        index_id: String,
        index: Path,
        mirdeep2_mapper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outputs: tuple(file('*.fa'), file('*.arf')),
    )

    script:
    def args = mirdeep2_mapper_args ?: ''
    def prefix = output_prefix ?: id

    """
    mapper.pl \\
        ${reads} \\
        ${args} \\
        -p ${index}/${index_id}  \\
        -o ${task.cpus} \\
        -s ${prefix}_collapsed.fa \\
        -t ${prefix}_reads_collapsed_vs_${index_id}_genome.arf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fa
    touch ${prefix}reads_vs_refdb.arf
    """
}
