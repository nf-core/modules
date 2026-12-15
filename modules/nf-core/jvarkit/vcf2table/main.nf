// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JVARKIT_VCF2TABLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path?,
        regions_file: Path?,
        pedigree: Path?,
        bcftools_args: String?,
        jvarkit_vcf2table_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.${extension}"),
    )

    script:
    def args1 = bcftools_args ?: ''
    def args2 = jvarkit_vcf2table_args ?: ''
    def prefix = output_prefix ?: id
    def ped = pedigree ? "--pedigree \"${pedigree}\"" : ""
    def regions_opt = regions_file ? (tbi ? " --regions-file" : " --targets-file") + " \"${regions_file}\" " : ""
    extension = getFileExtension(args2) /* custom function, see below */

    if ("${vcf}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    mkdir -p TMP

    bcftools view \\
        ${regions_opt} \\
        -Ov ${args1} \\
        "${vcf}" | \\
        jvarkit -Xmx${task.memory.toGiga()}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP vcf2table \\
            ${ped} \\
            ${args2} \\
        > "${prefix}.${extension}"

    rm -rf TMP
    """

    stub:
    def args2 = jvarkit_vcf2table_args ?: ''
    extension = getFileExtension(args2) /* custom function, see below */
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.${extension}"
    """
}

// Custom Function to get VCF extension
def getFileExtension(args: String) -> String {
    return args.contains("--format html") ? "html" : "txt"
}
