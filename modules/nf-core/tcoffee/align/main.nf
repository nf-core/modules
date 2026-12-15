// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TCOFFEE_ALIGN {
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
        tcoffee_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.aln{.gz,}"),
        // in the args there might be the request to generate a lib file, so the following is an optional output
        lib: file("*.*lib", optional: true),
    )

    script:
    def args = tcoffee_align_args ?: ''
    def prefix = output_prefix ?: id
    def tree_args = tree ? "-usetree ${tree}" : ""
    def template_args = template ? "-template_file ${template}" : ""
    def outfile = compress ? "stdout" : "${prefix}.aln"
    def default_out_format = ("-output" in args) ? "" : "-output fasta_aln"
    def write_output = compress ? " | pigz -cp ${task.cpus} > ${prefix}.aln.gz" : ""
    """
    export TEMP='./'
    export TMP_4_TCOFFEE="./"
    export HOME="./"
    t_coffee -seq ${fasta} \
        ${tree_args} \
        ${template_args} \
        ${args} \
        ${default_out_format} \
        -thread ${task.cpus} \
        -outfile ${outfile} \
        ${write_output}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    # Otherwise, tcoffee will crash when calling its version
    export TEMP='./'
    export TMP_4_TCOFFEE="./"
    export HOME="./"
    touch ${prefix}.aln${compress ? '.gz' : ''}
    """
}
