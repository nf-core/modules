// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LDAK_THINPREDICTORS {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        window_prune: String,
        window_kb: String,
        ldak_thinpredictors_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        thin_predictors: file("${prefix}.in"),
    )

    script:
    def args = ldak_thinpredictors_args ?: ''
    prefix = output_prefix ?: id
    """
    ldak6 \\
        --thin ${prefix} \\
        --bfile ${bed.baseName} \\
        --window-prune ${window_prune} \\
        --window-kb ${window_kb} \\
        --max-threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.in
    """
}
