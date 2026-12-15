// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_INDEP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        window_size: String,
        variant_count: String,
        variance_inflation_factor: String,
        plink_indep_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        prunein: file("*.prune.in"),
        pruneout: file("*.prune.out", optional: true),
    )

    script:
    def args = plink_indep_args ?: ''
    def prefix = output_prefix ?: id

    """
    plink \\
        --bed ${bed}  \\
        --bim ${bim}  \\
        --fam ${fam}  \\
        --threads ${task.cpus} \\
        --indep ${window_size} ${variant_count} ${variance_inflation_factor} \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.prune.in
    touch ${prefix}.prune.out
    """
}
