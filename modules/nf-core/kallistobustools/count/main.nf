// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KALLISTOBUSTOOLS_COUNT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        index: Path,
        t2g: Path,
        t1c: Path?,
        t2c: Path?,
        technology: String,
        workflow_mode: String,
        kallistobustools_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        count: file("*.count"),
        matrix: file("*.count/*/*.mtx"),
    )

    script:
    def args = kallistobustools_count_args ?: ''
    def prefix = output_prefix ?: id
    def cdna = t1c ? "-c1 ${t1c}" : ''
    def intron = t2c ? "-c2 ${t2c}" : ''
    def memory = task.memory.toGiga() - 1
    """
    kb \\
        count \\
        -t ${task.cpus} \\
        -i ${index} \\
        -g ${t2g} \\
        ${cdna} \\
        ${intron} \\
        -x ${technology} \\
        --workflow ${workflow_mode} \\
        ${args} \\
        -o ${prefix}.count \\
        -m ${memory}G \\
        ${reads.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}.count/counts_unfiltered/
    touch ${prefix}.count/counts_unfiltered/cells_x_genes.mtx
    """
}
