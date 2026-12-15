// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ECHTVAR_ANNO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        annotation_files: List<Path>,
        output_suffix: String?,
        echtvar_anno_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf.gz,bcf,bcf.gz}"),
    )

    script:
    def args = echtvar_anno_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = output_suffix ?: 'vcf.gz'
    def annotations = annotation_files ? "-e ${annotation_files.join(' -e ')}" : ''
    """
    echtvar \\
        anno \\
        ${args} \\
        ${annotations} \\
        ${vcf} \\
        ${prefix}.${suffix}

    """

    stub:
    def args = echtvar_anno_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = output_suffix ?: 'vcf.gz'
    def create_output = suffix.endsWith('.gz') ? "echo '' | bgzip -c > ${prefix}.${suffix}" : "touch ${prefix}.${suffix}"
    """
    echo ${args}

    ${create_output}
    """
}
