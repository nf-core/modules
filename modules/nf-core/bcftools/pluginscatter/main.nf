// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_PLUGINSCATTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path?,
        sites_per_chunk: Integer?,
        scatter: String?,
        scatter_file: Path?,
        regions: Path?,
        targets: Path?,
        bcftools_pluginscatter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        scatter: files("*{vcf,vcf.gz,bcf,bcf.gz}"),
        index: files("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_pluginscatter_args ?: ''
    def prefix = output_prefix ?: id

    def mandatory_arg = sites_per_chunk ? "--nsites-per-chunk ${sites_per_chunk}" : scatter ? "--scatter ${scatter}" : "--scatter-file ${scatter_file}"
    def regions_arg = regions ? "--regions-file ${regions}" : ""
    def targets_arg = targets ? "--targets-file ${targets}" : ""
    """
    bcftools plugin scatter \\
        ${vcf} \\
        ${mandatory_arg} \\
        ${regions_arg} \\
        ${targets_arg} \\
        --output ${prefix} \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${args}

    mv ${prefix}/* .
    """

    stub:
    def args = bcftools_pluginscatter_args ?: ''
    def prefix = output_prefix ?: id

    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def index = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""
    def create_cmd = extension.endsWith(".gz") ? "echo '' | gzip >" : "touch"
    def create_index_1 = extension.endsWith(".gz") && index ==~ /csi|tbi/ ? "touch ${prefix}0.${extension}.${index}" : ""
    def create_index_2 = extension.endsWith(".gz") && index ==~ /csi|tbi/ ? "touch ${prefix}1.${extension}.${index}" : ""
    def create_index_3 = extension.endsWith(".gz") && index ==~ /csi|tbi/ ? "touch ${prefix}2.${extension}.${index}" : ""

    """
    ${create_cmd} ${prefix}0.${extension}
    ${create_cmd} ${prefix}1.${extension}
    ${create_cmd} ${prefix}2.${extension}

    ${create_index_1}
    ${create_index_2}
    ${create_index_3}
    """
}
