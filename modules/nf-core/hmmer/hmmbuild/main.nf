// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_HMMBUILD {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        mxfile: Path?,
        hmmer_hmmbuild_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hmm: file("*.hmm.gz"),
        hmmbuildout: file("*.hmmbuild.txt"),
    )

    script:
    def args = hmmer_hmmbuild_args ?: ''
    def prefix = output_prefix ?: id
    def mxfileopt = mxfile ? "--mxfile ${mxfile}" : ""

    """
    hmmbuild \\
        ${args} \\
        --cpu ${task.cpus} \\
        -n ${prefix}  \\
        -o ${prefix}.hmmbuild.txt \\
        ${mxfileopt} \\
        ${prefix}.hmm \\
        ${alignment}

    gzip ${prefix}.hmm
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.hmm.gz
    touch ${prefix}.hmmbuild.txt
    """
}
