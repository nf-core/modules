// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_REMOVE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plink_genotype_file: Path,
        plink_variant_file: Path,
        plink_sample_file: Path,
        sample_exclude_list: Path,
        plink2_remove_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        remove_bim: file("*.bim", optional: true),
        remove_bed: file("*.bed", optional: true),
        remove_fam: file("*.fam", optional: true),
        remove_pgen: file("*.pgen", optional: true),
        remove_psam: file("*.psam", optional: true),
        remove_pvar: file("*.pvar", optional: true),
    )

    script:
    def args = plink2_remove_args ?: ''
    def prefix = output_prefix ?: id
    def mode = plink_genotype_file.extension == "pgen" ? '--pfile' : '--bfile'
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
        --remove ${sample_exclude_list} \\
        ${outtype} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    def input = plink_genotype_file.baseName
    def trio = plink_genotype_file.extension == 'pgen' ? "${prefix}.pgen ${prefix}.psam ${prefix}.pvar" : "${prefix}.bed ${prefix}.bim ${prefix}.fam"
    if (input == prefix) {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${trio}
    """
}
