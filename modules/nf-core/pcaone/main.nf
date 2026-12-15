// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PCAONE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        pcaone_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        eigvecs: file("*.eigvecs"),
        eigvecs2: file("*.eigvecs2"),
        eigvals: file("*.eigvals"),
        loadings: file("*.loadings", optional: true),
        mbim: file("*.mbim", optional: true),
        log: file("*.log"),
    )

    script:
    def args = pcaone_args ?: ''
    def prefix = output_prefix ?: id
    // bed/bim/fam must share the same file stem for PCAone's --bfile option
    def bfile = bed.baseName
    """
    PCAone \\
        --bfile ${bfile} \\
        --threads ${task.cpus} \\
        --out ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.eigvecs
    touch ${prefix}.eigvecs2
    touch ${prefix}.eigvals
    touch ${prefix}.log
    """
}
