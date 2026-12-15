// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBCCS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        pbi: Path,
        chunk_num: Integer,
        chunk_on: Integer,
        pbccs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.chunk*.bam"),
        pbi: file("*.chunk*.bam.pbi"),
        report_txt: file("*.report.txt"),
        report_json: file("*.report.json"),
        metrics: file("*.metrics.json.gz"),
    )

    script:
    def args = pbccs_args ?: ''
    def prefix = output_prefix ?: id
    """
    ccs \\
        ${bam} \\
        ${prefix}.chunk${chunk_num}.bam \\
        --report-file ${prefix}.chunk${chunk_num}.report.txt \\
        --report-json ${prefix}.chunk${chunk_num}.report.json \\
        --metrics-json ${prefix}.chunk${chunk_num}.metrics.json.gz \\
        --chunk ${chunk_num}/${chunk_on} \\
        -j ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.chunk1.bam
    touch ${prefix}.chunk1.bam.pbi
    touch ${prefix}.report.txt
    touch ${prefix}.report.json
    echo "" | gzip > ${prefix}.metrics.json.gz
    """
}
