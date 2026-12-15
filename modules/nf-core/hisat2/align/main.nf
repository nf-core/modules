// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process HISAT2_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        splicesites: Path?,
        save_unaligned: Boolean,
        hisat2_align_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        summary: file("*.log"),
        fastq: files("*fastq.gz", optional: true),
    )

    script:
    def args = hisat2_align_args ?: ''
    def prefix = output_prefix ?: id

    def ss = splicesites ? "--known-splicesite-infile ${splicesites}" : ''
    def rg = args.contains("--rg-id") ? "" : "--rg-id ${prefix} --rg SM:${prefix}"
    if (single_end) {
        def unaligned = save_unaligned ? "--un-gz ${prefix}.unmapped.fastq.gz" : ''
        """
        INDEX=`find -L ./ -name "*.1.ht2*" | sed 's/\\.1.ht2.*\$//'`
        hisat2 \\
            -x \$INDEX \\
            -U ${reads.join(' ')} \\
            ${ss} \\
            --summary-file ${prefix}.hisat2.summary.log \\
            --threads ${task.cpus} \\
            ${rg} \\
            ${unaligned} \\
            ${args} \\
            | samtools view -bS -F 4 -F 256 - > ${prefix}.bam
        """
    }
    else {
        def unaligned = save_unaligned ? "--un-conc-gz ${prefix}.unmapped.fastq.gz" : ''
        """
        INDEX=`find -L ./ -name "*.1.ht2*" | sed 's/\\.1.ht2.*\$//'`
        hisat2 \\
            -x \$INDEX \\
            -1 ${reads[0]} \\
            -2 ${reads[1]} \\
            ${ss} \\
            --summary-file ${prefix}.hisat2.summary.log \\
            --threads ${task.cpus} \\
            ${rg} \\
            ${unaligned} \\
            --no-mixed \\
            --no-discordant \\
            ${args} \\
            | samtools view -bS -F 4 -F 8 -F 256 - > ${prefix}.bam

        if [ -f ${prefix}.unmapped.fastq.1.gz ]; then
            mv ${prefix}.unmapped.fastq.1.gz ${prefix}.unmapped_1.fastq.gz
        fi
        if [ -f ${prefix}.unmapped.fastq.2.gz ]; then
            mv ${prefix}.unmapped.fastq.2.gz ${prefix}.unmapped_2.fastq.gz
        fi
        """
    }

    stub:
    def prefix = output_prefix ?: id
    def unaligned = save_unaligned ? "echo '' | gzip >  ${prefix}.unmapped_1.fastq.gz \n echo '' | gzip >  ${prefix}.unmapped_2.fastq.gz" : ''
    """
    ${unaligned}

    touch ${prefix}.hisat2.summary.log
    touch ${prefix}.bam
    """
}
