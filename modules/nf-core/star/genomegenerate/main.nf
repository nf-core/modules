// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAR_GENOMEGENERATE {
    tag "${fasta}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path?,
        star_genomegenerate_args: String?,
        samtools_args: String?,
        gawk_args: String?
    )

    output:
    record(
        id: id,
        index: file("star", type: 'dir'),
    )

    script:
    def args = star_genomegenerate_args ?: ''
    def args2 = samtools_args ?: ''
    def args3 = gawk_args ?: ''
    def args_list = args.tokenize()
    def memory = task.memory ? "--limitGenomeGenerateRAM ${(task.memory.toBytes() * 9).intdiv(10)}" : ''
    def include_gtf = gtf ? "--sjdbGTFfile ${gtf}" : ''
    if (args_list.contains('--genomeSAindexNbases')) {
        """
        mkdir star
        STAR \\
            --runMode genomeGenerate \\
            --genomeDir star/ \\
            --genomeFastaFiles ${fasta} \\
            ${include_gtf} \\
            --runThreadN ${task.cpus} \\
            ${memory} \\
            ${args}
        """
    }
    else {
        """
        samtools faidx ${args2} ${fasta}
        NUM_BASES=`gawk ${args3} '{sum = sum + \$2}END{if ((log(sum)/log(2))/2 - 1 > 14) {printf "%.0f", 14} else {printf "%d", int((log(sum)/log(2))/2 - 1)}}' ${fasta}.fai`

        mkdir star
        STAR \\
            --runMode genomeGenerate \\
            --genomeDir star/ \\
            --genomeFastaFiles ${fasta} \\
            ${include_gtf} \\
            --runThreadN ${task.cpus} \\
            --genomeSAindexNbases \$NUM_BASES \\
            ${memory} \\
            ${args}
        """
    }

    stub:
    if (gtf) {
        """
        mkdir star
        touch star/Genome
        touch star/Log.out
        touch star/SA
        touch star/SAindex
        touch star/chrLength.txt
        touch star/chrName.txt
        touch star/chrNameLength.txt
        touch star/chrStart.txt
        touch star/exonGeTrInfo.tab
        touch star/exonInfo.tab
        touch star/geneInfo.tab
        touch star/genomeParameters.txt
        touch star/sjdbInfo.txt
        touch star/sjdbList.fromGTF.out.tab
        touch star/sjdbList.out.tab
        touch star/transcriptInfo.tab
        """
    }
    else {
        """
        mkdir star
        touch star/Genome
        touch star/Log.out
        touch star/SA
        touch star/SAindex
        touch star/chrLength.txt
        touch star/chrName.txt
        touch star/chrNameLength.txt
        touch star/chrStart.txt
        touch star/genomeParameters.txt
        """
    }
}
