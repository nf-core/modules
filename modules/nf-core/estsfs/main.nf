// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ESTSFS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        e_config: Path,
        data: Path,
        seed: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sfs_out: file("${prefix}_sfs.txt"),
        pvalues_out: file("${prefix}_pvalues.txt"),
    )

    script:
    prefix = output_prefix ?: id
    """
    est-sfs ${e_config} ${data} ${seed} ${prefix}_sfs.txt ${prefix}_pvalues.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_sfs.txt
    touch ${prefix}_pvalues.txt
    """
}
