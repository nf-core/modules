// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAFFT_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        add: Path?,
        addfragments: Path?,
        addfull: Path?,
        addprofile: Path?,
        addlong: Path?,
        compress: Boolean,
        mafft_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fas: file("*.fas{.gz,}"),
    )

    script:
    def args = mafft_align_args ?: ''
    def prefix = output_prefix ?: id
    def add_opt = add ? "--add <(unpigz -cdf ${add})" : ''
    def addfragments_opt = addfragments ? "--addfragments <(unpigz -cdf ${addfragments})" : ''
    def addfull_opt = addfull ? "--addfull <(unpigz -cdf ${addfull})" : ''
    def addprofile_opt = addprofile ? "--addprofile <(unpigz -cdf ${addprofile})" : ''
    def addlong_opt = addlong ? "--addlong <(unpigz -cdf ${addlong})" : ''
    def write_output = compress ? " | pigz -cp ${task.cpus} > ${prefix}.fas.gz" : "> ${prefix}.fas"
    // Piping the output loses MAFFT's return value, but MAFFT cannot write into a process
    // substitution. Reading from one is fine, which is how the gzip-capable inputs work.
    if ("${fasta}" == "${prefix}.fas") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    mafft \\
        --thread ${task.cpus} \\
        ${add_opt} \\
        ${addfragments_opt} \\
        ${addfull_opt} \\
        ${addprofile_opt} \\
        ${addlong_opt} \\
        ${args} \\
        <(unpigz -cdf ${fasta}) \\
        ${write_output}
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fas") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    if [[ "${compress}" == "true" ]]; then
        echo "" | gzip > ${prefix}.fas.gz
    else
        touch ${prefix}.fas
    fi
    """
}
