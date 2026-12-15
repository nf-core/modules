// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PINTS_CALLER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: List<Path>,
        assay_type: String,
        pints_caller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        divergent_TREs: files("*_divergent_peaks.bed", optional: true),
        bidirectional_TREs: files("*_bidirectional_peaks.bed", optional: true),
        unidirectional_TREs: files("*_unidirectional_peaks.bed", optional: true),
        peakcalling_log: file("peakcalling_*.log"),
    )

    script:
    def args = pints_caller_args ?: ''
    def prefix = output_prefix ?: id
    // TODO handle bigwigs
    // def input_type  = ("${input[0]}".endsWith(".bam")) ? "--bam-file $input" :
    //                    ("$input".contains(".bw")) ? "--bw-pl ${input[0]} --bw-mn ${input[1]}" :
    //                    error "Please use bam or BigWig files"
    """
    pints_caller \\
        --bam-file ${bams.join(' ')} \\
        --save-to . \\
        --file-prefix ${prefix} \\
        --thread ${task.cpus} \\
        --dont-check-updates \\
        --exp-type ${assay_type} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_divergent_peaks.bed
    touch ${prefix}_bidirectional_peaks.bed
    touch ${prefix}_unidirectional_peaks.bed
    touch peakcalling_2026_08_05_14_20_53_41.log
    """
}
