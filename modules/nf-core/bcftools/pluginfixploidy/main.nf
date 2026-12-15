// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_PLUGINFIXPLOIDY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        index: Path,
        ploidy: Path?,
        sex: Path?,
        regions: Path?,
        targets: Path?,
        bcftools_pluginfixploidy_args: String?,
        bcftools_pluginfixploidy_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.{vcf,vcf.gz,bcf,bcf.gz}"),
        index: file("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_pluginfixploidy_args ?: '' // bcftools/common args before `--`
    def args2 = bcftools_pluginfixploidy_args2 ?: '' // plugin args after `--` (e.g. -f 2 -t GT)
    prefix = output_prefix ?: id
    def regions_arg = regions ? "--regions-file ${regions}" : ""
    def targets_arg = targets ? "--targets-file ${targets}" : ""
    def ploidy_arg = ploidy ? "-p ${ploidy}" : ""
    def sex_arg = sex ? "-s ${sex}" : ""

    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"

    """
    bcftools +fixploidy \\
        --output ${prefix}.${extension} \\
        ${regions_arg} \\
        ${targets_arg} \\
        ${args} \\
        --threads ${task.cpus} \\
        ${vcf} \\
        -- \\
        ${ploidy_arg} \\
        ${sex_arg} \\
        ${args2}
    """

    stub:
    def args = bcftools_pluginfixploidy_args ?: ''
    prefix = output_prefix ?: id
    extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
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
