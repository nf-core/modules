// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_FILTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plink_genotype_file: Path,
        plink_variant_file: Path,
        plink_sample_file: Path,
        plink2_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bim: file("*.bim", optional: true),
        bed: file("*.bed", optional: true),
        fam: file("*.fam", optional: true),
        pgen: file("*.pgen", optional: true),
        psam: file("*.psam", optional: true),
        pvar: file("*.pvar", optional: true),
    )

    script:
    def args = plink2_filter_args ?: ''
    def prefix = output_prefix ?: id
    def mode = plink_genotype_file.extension == 'pgen' ? '--pfile' : '--bfile'
    def outtype = plink_genotype_file.extension == "pgen" ? '--make-pgen' : '--make-bed'
    def input = plink_genotype_file.baseName
    if (input == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    plink2 \\
        ${mode} ${input} \\
        ${args} \\
        --threads ${task.cpus} \\
        ${outtype} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    def trio = plink_genotype_file.extension == 'pgen' ? "${prefix}.pfam ${prefix}.psam ${prefix}.pvar" : "${prefix}.bed ${prefix}.bim ${prefix}.fam"
    if (plink_genotype_file.baseName == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${trio}
    """
}
