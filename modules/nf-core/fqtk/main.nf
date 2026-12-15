// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FQTK {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sample_sheet: Path,
        fastq_folder: Path,
        fastq_readstructure_pairs: List<List<String>>,
        fqtk_args: String?
    )

    stage:
    // fastq_readstructure_pairs example:
    // [[<fastq name: string>, <read structure: string>], [example_R1.fastq.gz, 150T]]
    stageAs fastq_folder, 'input'

    output:
    // Demultiplexed file name changes depending on the arg '--output-types'
    record(
        id: id,
        sample_fastq: files('output/*.fq.gz'),
        metrics: file('output/demux-metrics.txt'),
        most_frequent_unmatched: files('output/unmatched*.fq.gz'),
    )

    script:
    def args = fqtk_args ?: ''
    // Join the absolute path from UNTAR.out.untar to the fastq file names
    def fastqs = fastq_readstructure_pairs.collect { pair -> "input/" + pair[0] }.join(" ")
    // Create a list of read structures, Example: 8B 8B 150T
    def read_structures = fastq_readstructure_pairs.collect { pair -> pair[1] }.join(" ")

    """
    mkdir output
    fqtk \\
        demux \\
            --inputs ${fastqs} \\
            --read-structures ${read_structures} \\
            --output output/ \\
            --sample-metadata ${sample_sheet} \\
            ${args}
    """

    stub:
    """
    mkdir -p output
    touch output/demux-metrics.txt
    echo "" | gzip > output/unmatched_R1.fq.gz
    echo "" | gzip > output/unmatched_R2.fq.gz

    awk 'NR>1 {print \$1}' ${sample_sheet} | while read sample_id; do
        echo "\${sample_id}"
        echo "" | gzip >  output/"\${sample_id}.R1.fq.gz"
        echo "" | gzip >  output/"\${sample_id}.R2.fq.gz"
    done
    """
}
