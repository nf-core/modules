// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        index: Path,
        regions: Path?,
        targets: Path?,
        samples: Path?,
        bcftools_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.gz"),
        index: file("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_call_args ?: ''
    def prefix = output_prefix ?: id
    def regions_file = regions ? "--regions-file ${regions}" : ""
    def targets_file = targets ? "--targets-file ${targets}" : ""
    def samples_file = samples ? "--samples-file ${samples}" : ""
    """
    bcftools view \\
        --output ${prefix}.vcf.gz \\
        ${regions_file} \\
        ${targets_file} \\
        ${samples_file} \\
        ${args} \\
        --threads ${task.cpus} \\
        ${vcf}
    """

    stub:
    def args = bcftools_call_args ?: ''
    def prefix = output_prefix ?: id
    def stub_index = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""
    def create_index = stub_index ==~ /csi|tbi/ ? "touch ${prefix}.vcf.gz.${stub_index}" : ""
    """
    echo "" | gzip > ${prefix}.vcf.gz
    ${create_index}
    """
}
