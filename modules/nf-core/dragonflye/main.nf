// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DRAGONFLYE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        shortreads: List<Path>,
        longreads: Path,
        dragonflye_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        contigs: files("*.fa"),
        log: file("dragonflye.log"),
        raw_contigs: file("{flye,miniasm,raven}.fasta"),
        gfa: file("{flye,miniasm,raven}-unpolished.gfa", optional: true),
        txt: file("flye-info.txt", optional: true),
    )

    script:
    def args = dragonflye_args ?: ''
    def prefix = output_prefix ?: id
    def memory = task.memory.toGiga()
    def shortreads_polishing = shortreads ? "--R1 ${shortreads[0]} --R2 ${shortreads[1]}" : ''
    """
    dragonflye \\
        --reads ${longreads} \\
        ${shortreads_polishing} \\
        ${args} \\
        --prefix ${prefix} \\
        --cpus ${task.cpus} \\
        --ram ${memory} \\
        --outdir ./ \\
        --force
    """

    stub:
    def prefix = output_prefix ?: id
    def args = dragonflye_args ?: ''
    def args_list = args.tokenize()

    assembler_name = args_list.contains("--assembler") ? args_list[args_list.indexOf('--assembler') + 1] : 'flye'

    """
    touch ${prefix}.fa
    touch ${prefix}.reoriented.fa
    touch dragonflye.log
    touch ${assembler_name}.fasta
    touch ${assembler_name}-unpolished.gfa
    if [ "${assembler_name}" == "flye" ]; then
        touch flye-info.txt
    fi
    """
}
