// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GT_SUFFIXERATOR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mode: String,
        gt_suffixerator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file(prefix, type: 'dir'),
    )

    script:
    if (mode !in ['dna', 'protein']) {
        error("Mode must be one of 'dna', or 'protein'")
    }
    def args = gt_suffixerator_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir \\
        "${prefix}"

    gt \\
        suffixerator \\
        -${mode} \\
        ${args} \\
        -db ${fasta} \\
        -indexname ${prefix}/suffixerator
    """

    stub:
    if (mode !in ['dna', 'protein']) {
        error("Mode must be one of 'dna', or 'protein'")
    }
    prefix = output_prefix ?: id
    def touch_ssp = mode == "protein" ? "touch ${prefix}/suffixerator.ssp" : ''
    """
    mkdir ${prefix}

    touch ${prefix}/suffixerator.esq
    touch ${prefix}/suffixerator.prj
    ${touch_ssp}
    """
}
