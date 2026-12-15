// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KALIGN_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        compress: Boolean,
        kalign_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        alignment: file("*.aln{.gz,}"),
    )

    script:
    def args = kalign_align_args ?: ''
    def prefix = output_prefix ?: id
    def write_output = compress ? ">(pigz -cp ${task.cpus} > ${prefix}.aln.gz)" : "${prefix}.aln"
    """
    error_handler() {
    exit_code=\$?
        if [ \$exit_code -eq 132 ]; then
            echo "KALIGN failed because is incompatible with some CPU types, see https://github.com/TimoLassmann/kalign/issues/46."
        else
            trap - ERR
            return \$exit_code
        fi
    }

    trap 'error_handler' ERR

    unpigz -cdf ${fasta} | \\
    kalign \\
        ${args} \\
        -n ${task.cpus} \\
        -o ${write_output}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.aln${compress ? '.gz' : ''}
    """
}
