// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BOWTIE_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        save_unaligned: Boolean,
        bowtie_align_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file('*.bam'),
        log: file('*.out'),
        fastq: file('*fastq.gz', optional: true),
    )

    script:
    def args = bowtie_align_args ?: ''
    def args2 = samtools_args ?: ''
    prefix = output_prefix ?: id
    def unaligned = save_unaligned ? "--un ${prefix}.unmapped.fastq" : ''
    def endedness = single_end ? reads.join(' ') : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    INDEX=\$(find -L ./ -name "*.3.ebwt" | sed 's/\\.3.ebwt\$//')

    bowtie \\
        --threads ${task.cpus} \\
        --sam \\
        -x \$INDEX \\
        -q \\
        ${unaligned} \\
        ${args} \\
        ${endedness} \\
        2>| >(tee ${prefix}.out >&2) \\
        | samtools view ${args2} -@ ${task.cpus} -bS -o ${prefix}.bam -

    if [ -f ${prefix}.unmapped.fastq ]; then
        gzip ${prefix}.unmapped.fastq
    fi
    if [ -f ${prefix}.unmapped_1.fastq ]; then
        gzip ${prefix}.unmapped_1.fastq
        gzip ${prefix}.unmapped_2.fastq
    fi
    """

    stub:
    prefix = output_prefix ?: id
    def unaligned = save_unaligned
        ? single_end
            ? "echo '' | gzip > ${prefix}.unmapped.fastq.gz"
            : "echo '' | gzip > ${prefix}.unmapped_1.fastq.gz; echo '' | gzip > ${prefix}.unmapped_2.fastq.gz"
        : ''
    """
    touch ${prefix}.bam
    touch ${prefix}.out
    ${unaligned}
    """
}
