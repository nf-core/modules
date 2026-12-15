// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICHORCNA_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        wig: Path,
        gc_wig: Path,
        map_wig: Path?,
        normal_wig: Path?,
        normal_background: Path?,
        centromere: Path?,
        rep_time_wig: Path?,
        exons: Path?,
        ichorcna_run_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/ichorcna_run.R", checkIfExists: true), 'ichorcna_run.R'

    output:
    record(
        id: id,
        rdata: file("${prefix}.RData"),
        seg: file("${prefix}.seg"),
        cna_seg: file("${prefix}.cna.seg"),
        seg_txt: file("${prefix}.seg.txt"),
        corrected_depth: file("${prefix}.correctedDepth.txt"),
        ichorcna_params: file("${prefix}.params.txt"),
        plots: files("${prefix}/*.pdf"),
        genome_plot: file("**/${prefix}_genomeWide.pdf")
    )

    script:
    // args are R code passed as one single-quoted shell argument; escape quotes such as scStates='c(1,3)'
    def args = (ichorcna_run_args ?: '').replace("'", "'\\''")
    prefix = output_prefix ?: id
    """
    ./ichorcna_run.R '${wig.name}' '${prefix}' '${task.cpus}' '${gc_wig.name}' '${normal_wig?.name ?: ''}' '${normal_background?.name ?: ''}' '${map_wig?.name ?: ''}' '${centromere?.name ?: ''}' '${rep_time_wig?.name ?: ''}' '${exons?.name ?: ''}' '${args}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.RData
    touch ${prefix}.seg
    touch ${prefix}.cna.seg
    touch ${prefix}.seg.txt
    touch ${prefix}.correctedDepth.txt
    touch ${prefix}.params.txt
    mkdir ${prefix}
    touch ${prefix}/${prefix}_genomeWide.pdf
    """

}
