// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_INFEREXPERIMENT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path,
        rseqc_inferexperiment_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.infer_experiment.txt"),
    )

    script:
    def args = rseqc_inferexperiment_args ?: ''
    def prefix = output_prefix ?: id
    """
    infer_experiment.py \\
        -i ${bam} \\
        -r ${bed} \\
        ${args} \\
        > ${prefix}.infer_experiment.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.infer_experiment.txt
    """
}
