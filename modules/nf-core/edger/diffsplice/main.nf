// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EDGER_DIFFSPLICE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        counts: Path,
        contrast_variable: String?,
        reference: String?,
        target: String?,
        formula: String?,
        comparison: String?,
        edger_diffsplice_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/edger_diffsplice.R", checkIfExists: true), 'edger_diffsplice.R'

    output:
    record(
        id: id,
        expression: file("*.edger.diffsplice.expression.tsv"),
        results: file("*.edger.diffsplice.results.tsv"),
        simes: file("*.edger.diffsplice.simes.tsv"),
        gene: file("*.edger.diffsplice.gene.tsv"),
        plots: files("*.edger.diffsplice.*.pdf"),
        bcv_plot: file("*.edger.bcv.png"),
        dgelist: file("*.DGEList.edger.rds"),
        rdata: file("*.DGEGLM.edger.rds"),
        lrt: file("*.DGELRT.edger.rds"),
        expression_lrt: file("*.DGELRT.expression.edger.rds"),
        model: file("*.edger.model.txt"),
        session_info: file("*.R_sessionInfo.log"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = edger_diffsplice_args ?: ''
    """
    ./edger_diffsplice.R \\
        '${prefix}' \\
        '${counts.name}' \\
        '${samplesheet.name}' \\
        '${contrast_variable ?: ''}' \\
        '${reference ?: ''}' \\
        '${target ?: ''}' \\
        '${formula ?: ''}' \\
        '${comparison ?: ''}' \\
        '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.edger.diffsplice.expression.tsv
    touch ${prefix}.edger.diffsplice.results.tsv
    touch ${prefix}.edger.diffsplice.simes.tsv
    touch ${prefix}.edger.diffsplice.gene.tsv
    touch ${prefix}.edger.diffsplice.results.pdf
    touch ${prefix}.edger.diffsplice.simes.pdf
    touch ${prefix}.edger.diffsplice.gene.pdf
    touch ${prefix}.edger.bcv.png
    touch ${prefix}.DGEList.edger.rds
    touch ${prefix}.DGEGLM.edger.rds
    touch ${prefix}.DGELRT.edger.rds
    touch ${prefix}.DGELRT.expression.edger.rds
    touch ${prefix}.edger.model.txt
    touch ${prefix}.R_sessionInfo.log
    """
}
