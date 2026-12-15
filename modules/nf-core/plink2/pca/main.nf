// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_PCA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        npcs: Integer?,
        use_approx: Boolean?,
        pgen: Path,
        psam: Path,
        pvar: Path,
        plink2_pca_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        evecfile: file("*.eigenvec"),
        evfile: file("*.eigenval"),
        logfile: file("*.log"),
    )

    script:
    def args = plink2_pca_args ?: ''
    def prefix = output_prefix ?: id
    def approx_option = use_approx ? "approx" : ""
    def n_pcs = npcs ?: 10
    """
    plink2 \\
        --pca ${n_pcs} ${approx_option} \\
        --memory ${task.memory.toMega()} \\
        ${args} \\
        --threads ${task.cpus} \\
        --pfile ${pgen.baseName} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.eigenvec
    touch ${prefix}.eigenval
    touch ${prefix}.log
    """
}
