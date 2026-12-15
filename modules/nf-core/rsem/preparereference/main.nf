// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEM_PREPAREREFERENCE {
    tag "${fasta}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        rsem_preparereference_args: String?,
        star_args: String?
    )

    stage:
    stageAs fasta, 'rsem/*'

    output:
    record(
        id: id,
        index: file("rsem", type: 'dir'),
        transcript_fasta: file("*transcripts.fa"),
    )

    script:
    def args = rsem_preparereference_args ?: ''
    def args2 = star_args ?: ''
    def args_list = args.tokenize()
    if (args_list.contains('--star')) {
        args_list = args_list.findAll { arg -> !arg.contains('--star') }.toList()
        def memory = task.memory ? "--limitGenomeGenerateRAM ${task.memory.toBytes() - 100000000}" : ''
        """
        STAR \\
            --runMode genomeGenerate \\
            --genomeDir rsem/ \\
            --genomeFastaFiles ${fasta} \\
            --sjdbGTFfile ${gtf} \\
            --runThreadN ${task.cpus} \\
            ${memory} \\
            ${args2}

        rsem-prepare-reference \\
            --gtf ${gtf} \\
            --num-threads ${task.cpus} \\
            ${args_list.join(' ')} \\
            ${fasta} \\
            rsem/genome

        cp rsem/genome.transcripts.fa .
        """
    }
    else {
        """
        rsem-prepare-reference \\
            --gtf ${gtf} \\
            --num-threads ${task.cpus} \\
            ${args} \\
            ${fasta} \\
            rsem/genome

        cp rsem/genome.transcripts.fa .
        """
    }

    stub:
    """
    touch genome.transcripts.fa
    """
}
