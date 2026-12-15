// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MALT_RUN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastqs: List<Path>,
        index: Path,
        malt_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rma6: files("*.rma6"),
        alignments: files("*.{tab,text,sam,tab.gz,text.gz,sam.gz}", optional: true),
        log: file("*.log"),
    )

    script:
    def args = malt_run_args ?: ''
    def prefix = output_prefix ?: id
    """
    malt-run \\
        -t ${task.cpus} \\
        -v \\
        -o . \\
        ${args} \\
        --inFile ${fastqs.join(' ')} \\
        --index ${index}/ |& tee ${prefix}-malt-run.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-malt-run.log
    touch ${prefix}.rma6
    touch ${prefix}.sam
    """
}
