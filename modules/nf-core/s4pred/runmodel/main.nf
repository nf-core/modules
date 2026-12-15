// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process S4PRED_RUNMODEL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        s4pred_runmodel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        preds: file(prefix, type: 'dir'),
    )

    script:
    def args = s4pred_runmodel_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}

    run_model \\
        ${args} \\
        --threads ${task.cpus} \\
        --save-files \\
        --outdir ${prefix} \\
        ${fasta}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/test.ss2
    """
}
