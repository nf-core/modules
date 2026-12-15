// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NANOMONSV_GET {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor_bam: Path,
        tumor_bai: Path,
        tumor_parse_files: List<Path>,
        control_bam: Path?,
        control_bai: Path?,
        control_parse_files: List<Path>?,
        ref: Path,
        ref_index: Path,
        simple_repeat_bed: Path?,
        simple_repeat_bed_index: Path?,
        control_panel_files: List<Path>?,
        control_id: String?,
        nanomonsv_get_args: String?,
        output_prefix: String?,
        output_prefix2: String?
    )

    output:
    record(
        id: id,
        result_txt: file("${prefix}.nanomonsv.result.txt"),
        result_vcf: file("${prefix}.nanomonsv.result.vcf"),
        supporting_read: file("${prefix}.nanomonsv.supporting_read.txt"),
        sbnd_result_txt: file("${prefix}.nanomonsv.sbnd.result.txt", optional: true),
        sbnd_result_vcf: file("${prefix}.nanomonsv.sbnd.result.vcf", optional: true),
    )

    script:
    def args = nanomonsv_get_args ?: ''
    prefix = output_prefix ?: id
    prefix2 = output_prefix2 ?: "${control_id}"

    def simple_repeat_arg = simple_repeat_bed ? "--simple_repeat_bed ${simple_repeat_bed}" : ""
    def control_args = control_bam ? "--control_bam ${control_bam} --control_prefix ${prefix2}" : ""

    """
    nanomonsv get \\
        ${args} \\
        --processes ${task.cpus} \\
        ${control_args} \\
        ${simple_repeat_arg} \\
        ${prefix} \\
        ${tumor_bam} \\
        ${ref}
    """

    stub:
    def args = nanomonsv_get_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.nanomonsv.result.txt
    touch ${prefix}.nanomonsv.result.vcf
    touch ${prefix}.nanomonsv.supporting_read.txt
    touch ${prefix}.nanomonsv.sbnd.result.txt
    touch ${prefix}.nanomonsv.sbnd.result.vcf
    """
}
