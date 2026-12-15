// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JVARKIT_VCFFILTERJDK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path?,
        regions_file: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        code: Path?,
        pedigree: Path?,
        bcftools_view_args: String?,
        jvarkit_vcffilterjdk_args: String?,
        bcftools_view_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.${extension}"),
        tbi: file("*.tbi", optional: true),
        csi: file("*.csi", optional: true),
    )

    script:
    def args1 = bcftools_view_args ?: ''
    def args2 = jvarkit_vcffilterjdk_args ?: ''
    def args3 = bcftools_view_args2 ?: ''
    def prefix = output_prefix ?: id
    def script_file = code ? "--script \"${code}\"" : ""
    def pedigree_file = pedigree ? " --pedigree \"${pedigree}\" " : ""
    def regions_cmd = regions_file ? (tbi ? " --regions-file" : " --targets-file") + " \"${regions_file}\" " : ""

    extension = getVcfExtension(args3)

    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    mkdir -p TMP

    bcftools view \\
        -O v \\
        ${regions_cmd} \\
        ${args1} \\
        "${vcf}" |\\
        jvarkit -Xmx${task.memory.toGiga()}g -XX:-UsePerfData -Djava.io.tmpdir=TMP vcffilterjdk \\
            ${pedigree_file} \\
            ${script_file} \\
            ${args2} |\\
        bcftools view \\
            --output "${prefix}.${extension}" \\
            ${args3}

    rm -rf TMP
    """

    stub:
    def args3 = bcftools_view_args2 ?: ''
    extension = getVcfExtension(args3)
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.${extension}"
    """
}

// Custom Function to get VCF extension
def getVcfExtension(args: String) -> String {
    return args.contains("--output-type b") || args.contains("-Ob")
        ? "bcf.gz"
        : args.contains("--output-type u") || args.contains("-Ou")
            ? "bcf"
            : args.contains("--output-type z") || args.contains("-Oz")
                ? "vcf.gz"
                : args.contains("--output-type v") || args.contains("-Ov")
                    ? "vcf"
                    : "vcf"
}
