// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ALIGNOTH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        bed: Path?,
        vcf: Path?,
        tbi: Path?,
        alignoth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("${prefix}.html", optional: true),
        output: file("${prefix}", type: 'dir', optional: true),
        vl_json: file("${prefix}.vl.json", optional: true)
    )

    script:
    def args = alignoth_args ?: ''
    prefix = output_prefix ?: id
    def output_cmd = args.contains('--html')
        ? "--html > ${prefix}.html"
        : args.contains('--json') ? "> ${prefix}.vl.json" : "--output ${prefix}"
    def dir_cmd = output_cmd.contains('--output') ? "mkdir ${prefix}" : ""
    def vcf_cmd = vcf ? "--vcf ${vcf}" : ""
    def bed_cmd = bed ? "--bed ${bed}" : ""
    // --html is added with output_cmd and --json is not a flag used by the tool and is just here for easier module usage
    def args_corrected = args.replace('--html', '').replace('--json', '').trim()
    def touch_cmd = tbi ? "touch ${bai} && touch ${tbi}" : "touch ${bai}"
    """
    ${touch_cmd}
    ${dir_cmd}

    alignoth \\
        ${args_corrected} \\
        --bam-path ${bam} \\
        --reference ${fasta} \\
        ${vcf_cmd} \\
        ${bed_cmd} \\
        ${output_cmd}
    """

    stub:
    def args = alignoth_args ?: ''
    prefix = output_prefix ?: id
    def output_cmd = args.contains('--html')
        ? "${prefix}.html"
        : args.contains('--json') ? "${prefix}.vl.json" : ""
    def dir_cmd = args.contains('--html') || args.contains('--json') ? "" : "mkdir ${prefix}"
    def touch_cmd = output_cmd ? "touch ${output_cmd}" : ""
    """
    echo ${args}
    ${dir_cmd}
    ${touch_cmd}
    """
}
