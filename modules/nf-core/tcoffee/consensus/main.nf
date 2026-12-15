// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_CONSENSUS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: List<Path>,
        tree: Path?,
        compress: Boolean,
        tcoffee_consensus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.{aln,aln.gz}"),
        eval: files("*.{score_html,sp_ascii}", optional: true),
    )

    script:
    def args = tcoffee_consensus_args ?: ''
    def prefix = output_prefix ?: id
    def tree_args = tree ? "-usetree ${tree}" : ""
    def outfile = compress ? "stdout" : "${prefix}.aln"
    def write_output = compress ? " | pigz -cp ${task.cpus} > ${prefix}.aln.gz" : ""
    """
    export TEMP='./'
    t_coffee -aln ${aln.join(' ')} \
        ${tree_args} \
        ${args} \
        -thread ${task.cpus} \
        -outfile ${outfile} \
        ${write_output}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export TEMP='./'
    touch ${prefix}.aln${compress ? '.gz' : ''}
    """
}
