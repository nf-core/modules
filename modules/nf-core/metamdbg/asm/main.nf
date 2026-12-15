// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAMDBG_ASM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        input_type: String,
        metamdbg_asm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        contigs: file("*.contigs.fasta.gz"),
        log: file("*.metaMDBG.log"),
    )

    script:
    def args = metamdbg_asm_args ?: ''
    def prefix = output_prefix ?: id
    if (!(input_type in ["hifi", "ont"])) {
        error("ERROR: input_type must be one of either 'hifi' or 'ont'.")
    }
    """
    metaMDBG asm \\
        --threads ${task.cpus} \\
        --out-dir . \\
        ${args} \\
        --in-${input_type} ${reads.join(' ')}

    rm -r tmp/

    mv contigs.fasta.gz ${prefix}.contigs.fasta.gz
    mv metaMDBG.log ${prefix}.metaMDBG.log
    """

    stub:
    def args = metamdbg_asm_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}.metaMDBG.log
    echo "" | gzip > ${prefix}.contigs.fasta.gz
    """
}
