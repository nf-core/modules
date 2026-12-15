// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_PLUGINFILLTAGS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        regions: Path?,
        targets: Path?,
        samples: Path?,
        bcftools_pluginfilltags_args: String?,
        bcftools_pluginfilltags_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,vcf.gz,bcf,bcf.gz}"),
        index: file("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_pluginfilltags_args ?: ''
    def args2 = bcftools_pluginfilltags_args2 ?: ''
    prefix = output_prefix ?: id
    def regions_file = regions ? "--regions-file ${regions}" : ""
    def targets_file = targets ? "--targets-file ${targets}" : ""
    def samples_file = samples ? "--samples-file ${samples}" : ""
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf.gz"

    if (input.name == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    bcftools +fill-tags \\
        --output ${prefix}.${extension} \\
        ${regions_file} \\
        ${targets_file} \\
        ${args} \\
        --threads ${task.cpus} \\
        ${input} \\
        -- \\
        ${samples_file} \\
        ${args2}
    """

    stub:
    def args = bcftools_pluginfilltags_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf.gz"
    def stub_index = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index = extension.endsWith(".gz") && stub_index ==~ /csi|tbi/ ? "touch ${prefix}.${extension}.${stub_index}" : ""
    """
    ${create_cmd} ${prefix}.${extension}
    ${create_index}
    """
}
