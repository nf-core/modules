// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IDEMUX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        samplesheet: Path,
        idemux_args: String?
    )

    output:
    record(
        id: id,
        fastq: files("[!undetermined]*.fastq.gz"),
        undetermined: files("undetermined_R?.fastq.gz", optional: true),
        stats: file("demultipexing_stats.tsv"),
    )

    script:
    def args = idemux_args ?: ''

    """
    idemux \\
        --r1 ${reads[0]} \\
        --r2 ${reads[1]} \\
        --sample-sheet ${samplesheet} \\
        --out . \\
        ${args}
    """

    stub:
    """
    echo -e "sample_name\twritten_reads" > demultipexing_stats.tsv

    sed 1d ${samplesheet} | while IFS=, read -r sampleName _ _ _; do
        touch "\${sampleName}_R1.fastq"
        touch "\${sampleName}_R2.fastq"
        echo -e "\${sampleName}\t100" >> demultipexing_stats.tsv
    done

    touch undetermined_R1.fastq
    touch undetermined_R2.fastq
    gzip *.fastq
    """
}
