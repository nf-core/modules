// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_PLUGINSPLIT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        samples: Path?,
        groups: Path?,
        regions: Path?,
        targets: Path?,
        bcftools_pluginsplit_args: String?
    )

    stage:
    stageAs vcf, 'input/*'
    stageAs tbi, 'input/*'

    output:
    record(
        id: id,
        vcf: files("*.{vcf,vcf.gz,bcf,bcf.gz}"),
        index: files("*.{tbi,csi}", optional: true),
    )

    script:
    def args = bcftools_pluginsplit_args ?: ''

    def samples_arg = samples ? "--samples-file ${samples}" : ""
    def groups_arg = groups ? "--groups-file ${groups}" : ""
    def regions_arg = regions ? "--regions-file ${regions}" : ""
    def targets_arg = targets ? "--targets-file ${targets}" : ""

    """
    bcftools plugin split \\
        ${args} \\
        ${vcf} \\
        ${samples_arg} \\
        ${groups_arg} \\
        ${regions_arg} \\
        ${targets_arg} \\
        --output .
    """

    stub:
    def args = bcftools_pluginsplit_args ?: ''

    def extension = args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
    def index_ext = args.contains("--write-index=tbi") || args.contains("-W=tbi")
        ? "tbi"
        : args.contains("--write-index=csi") || args.contains("-W=csi")
            ? "csi"
            : args.contains("--write-index") || args.contains("-W")
                ? "csi"
                : ""
    def determination_file = samples ?: targets
    def create_cmd = extension ==~ /vcf|bcf/ ? "touch " : "echo '' | gzip > "
    """
    cut -f 3 ${determination_file} | sed -e 's/\$/.${extension}/' > files.txt
    while IFS= read -r filename;
        do ${create_cmd} "./\$filename";
        if [ -n "${index_ext}" ]; then
            index_file=\$(sed -e 's/\$/.${index_ext}/' <<< \$filename);
            touch ./\$index_file;
        fi;
    done < files.txt
    """
}
