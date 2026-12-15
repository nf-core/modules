// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EAGLE2 {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        ref_vcf: Path?,
        ref_index: Path?,
        map: Path,
        eagle2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phased_variants: file("*.{vcf,vcf.gz,bcf}"),
    )

    script:
    def args = eagle2_args ?: ''
    def prefix = output_prefix ?: id
    def input_cmd = ref_vcf ? "--vcfTarget ${input}" : "--vcf ${input}"
    def vcfref_cmd = ref_vcf ? "--vcfRef ${ref_vcf}" : ""
    """
    eagle \\
        ${input_cmd} \\
        ${vcfref_cmd} \\
        --geneticMapFile ${map} \\
        ${args} \\
        --numThreads ${task.cpus} \\
        --outPrefix ${prefix}
    """

    stub:
    def args = eagle2_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("--vcfOutFormat z")
        ? "vcf.gz"
        : args.contains("--vcfOutFormat v")
            ? "vcf"
            : args.contains("--vcfOutFormat b")
                ? "bcf"
                : args.contains("--vcfOutFormat u")
                    ? "bcf"
                    : "vcf.gz"
    def create_cmd = extension.endsWith("gz") ? "echo '' | bgzip >" : "touch"
    """
    ${create_cmd} ${prefix}.${extension}
    """
}
