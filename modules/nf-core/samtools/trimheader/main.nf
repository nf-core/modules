// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_TRIMHEADER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        samtools_trimheader_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bam, 'input/*'
    stageAs bai, 'input/*'

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = samtools_trimheader_args ?: ''
    def prefix = output_prefix ?: id
    """
    samtools idxstats --threads ${task.cpus} ${bam} > idxstats.tsv
    {
        samtools view -H ${bam} \\
            | awk -F '\\t' 'NR == FNR { if (\$3 + \$4 > 0) keep[\$1]; next } !/^@SQ/ || (substr(\$2, 4) in keep)' idxstats.tsv -
        samtools view --threads ${task.cpus} ${bam}
    } | samtools view ${args} --threads ${task.cpus} -b -o ${prefix}.bam -
    rm idxstats.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
