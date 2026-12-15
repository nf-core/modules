// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_TNHAPLOTYPER2 {
    tag id
    label 'process_high'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_index: List<Path>,
        intervals: Path?,
        dict: Path,
        fasta: Path,
        fai: Path,
        germline_resource: Path?,
        germline_resource_tbi: Path?,
        panel_of_normals: Path?,
        panel_of_normals_tbi: Path?,
        emit_orientation_data: Boolean,
        emit_contamination_data: Boolean,
        sentieon_tnhaplotyper2_args: String?,
        sentieon_tnhaplotyper2_args2: String?,
        sentieon_tnhaplotyper2_args3: String?,
        sentieon_tnhaplotyper2_args4: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        orientation_data: file("*.orientation_data.tsv", optional: true),
        contamination_data: file("*.contamination_data.tsv", optional: true),
        contamination_segments: file("*.segments", optional: true),
        stats: file("*.stats"),
        vcf: file("*.vcf.gz"),
        index: file("*.vcf.gz.tbi"),
    )

    script:
    def args = sentieon_tnhaplotyper2_args ?: '' // options for "sentieon driver"
    def args2 = sentieon_tnhaplotyper2_args2 ?: '' // options for the TNhaplotyper2 algorithm. It could be something like "--tumor_sample <tumour_id> --normal_sample <normal_id>"
    def args3 = sentieon_tnhaplotyper2_args3 ?: '' // options for the OrientationBias algorithm. It could be something like "--tumor_sample <tumour_id>"
    def args4 = sentieon_tnhaplotyper2_args4 ?: '' // options for the ContaminationModel algorithm. It could be something like "--tumor_sample <tumour_id> --normal_sample <normal_id>"
    def prefix = output_prefix ?: id
    def gr_command = germline_resource ? "--germline_vcf ${germline_resource}" : ""
    def interval_command = intervals ? "--interval ${intervals}" : ""
    def pon_command = panel_of_normals ? "--pon ${panel_of_normals}" : ""
    def inputs = input.collect { in -> "-i ${in}" }.join(" ")
    def orientation_bias_cmd = ""
    def contamination_cmd = ""

    if (emit_orientation_data) {
        orientation_bias_cmd = "--algo OrientationBias ${args3} ${prefix}.orientation_data.tsv"
    }

    if (emit_contamination_data) {
        contamination_cmd = "--algo ContaminationModel ${args4} --vcf ${germline_resource} --tumor_segments ${prefix}.segments ${prefix}.contamination_data.tsv"
    }

    def sentieonLicense = secrets.SENTIEON_LICENSE_BASE64
        ? "export SENTIEON_LICENSE=\$(mktemp);echo -e \"${secrets.SENTIEON_LICENSE_BASE64}\" | base64 -d > \$SENTIEON_LICENSE; "
        : ""
    """
    ${sentieonLicense}

    sentieon driver \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        ${args} \\
        ${inputs} \\
        ${interval_command} \\
        --algo TNhaplotyper2 \\
        ${args2} \\
        ${gr_command} \\
        ${pon_command} \\
        ${prefix}.vcf.gz \\
        ${orientation_bias_cmd} \\
        ${contamination_cmd}
    """

    stub:
    def prefix = output_prefix ?: id
    def orientation = emit_orientation_data ? "touch ${prefix}.orientation_data.tsv" : ""
    def contamination = emit_contamination_data ? "touch ${prefix}.{contamination_data.tsv,segments}" : ""
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.vcf.gz.stats
    ${orientation}
    ${contamination}
    """
}
