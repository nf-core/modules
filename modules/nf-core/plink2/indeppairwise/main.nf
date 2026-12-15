// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_INDEPPAIRWISE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plink_genotype_file: Path,
        plink_variant_file: Path,
        plink_sample_file: Path,
        win: String,
        step: String,
        r2: String,
        plink2_indeppairwise_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        prune_in: file("*.prune.in"),
        prune_out: file("*.prune.out"),
    )

    script:
    def args = plink2_indeppairwise_args ?: ''
    def prefix = output_prefix ?: id
    def mode = plink_genotype_file.extension == 'pgen' ? '--pfile' : '--bfile'
    def input = plink_genotype_file.baseName
    """
    plink2 \\
        ${mode} ${input} \\
        ${args} \\
        --indep-pairwise ${win} ${step} ${r2} \\
        --threads ${task.cpus} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.prune.in
    touch ${prefix}.prune.out
    """
}
