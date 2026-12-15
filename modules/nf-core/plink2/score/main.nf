// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_SCORE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pgen: Path,
        psam: Path,
        pvar: Path,
        scorefile: Path,
        plink2_score_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        score: file("*.sscore"),
    )

    script:
    def args = plink2_score_args ?: ''
    def prefix = output_prefix ?: id
    def mem_mb = task.memory.toMega() // plink is greedy
    """
    plink2 \\
        --threads ${task.cpus} \\
        --memory ${mem_mb} \\
        --pfile ${pgen.baseName} \\
        --score ${scorefile} \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.sscore
    """
}
