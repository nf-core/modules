// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_REGRESSIVE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        tree: Path?,
        template: Path?,
        accessory_information: List<Path>?,
        compress: Boolean,
        tcoffee_regressive_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.aln{.gz,}"),
    )

    script:
    def args = tcoffee_regressive_args ?: ''
    def prefix = output_prefix ?: id
    def tree_args = tree ? "-reg_tree ${tree}" : ""
    def template_args = template ? "-template_file ${template}" : ""
    def default_out_format = ("-output" in args) ? "" : "-output fasta_aln"
    def outfile = compress ? "stdout" : "${prefix}.aln"
    """
    export TEMP='./'
    t_coffee -reg \
        -seq ${fasta} \
        ${tree_args} \
        ${template_args} \
        ${args} \
        ${default_out_format} \
        -reg_thread ${task.cpus} \
        -outfile ${outfile}

    if [ "${compress}" = true ]; then
        pigz -cp ${task.cpus} < stdout > ${prefix}.aln.gz
        rm stdout
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    # Otherwise, tcoffee will crash when calling its version
    export TEMP='./'
    touch ${prefix}.aln${compress ? '.gz' : ''}
    """
}
