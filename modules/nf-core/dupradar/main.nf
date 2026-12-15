// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DUPRADAR {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        strandedness: String?,
        bam: Path,
        gtf: Path,
        dupradar_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/dupradar.r", checkIfExists: true), 'dupradar.r'

    output:
    record(
        id: id,
        scatter2d: file("*_duprateExpDens.pdf"),
        boxplot: file("*_duprateExpBoxplot.pdf"),
        hist: file("*_expressionHist.pdf"),
        dupmatrix: file("*_dupMatrix.txt"),
        intercept_slope: file("*_intercept_slope.txt"),
        multiqc: files("*_mqc.txt"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def args = dupradar_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./dupradar.r '${bam.name}' '${prefix}' '${gtf.name}' '${task.cpus}' '${args}' '${strandedness ?: ''}' '${single_end}'
    """

    stub:
    """
    touch ${id}_duprateExpDens.pdf
    touch ${id}_duprateExpBoxplot.pdf
    touch ${id}_expressionHist.pdf
    touch ${id}_dupMatrix.txt
    touch ${id}_intercept_slope.txt
    touch ${id}_dup_intercept_mqc.txt
    touch ${id}_duprateExpDensCurve_mqc.txt
    touch ${id}.R_sessionInfo.log
    """
}
