// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GETORGANELLE_FROMREADS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: List<Path>,
        organelle_type: String,
        db: Path,
        getorganelle_fromreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("results/${prefix}.${organelle_type}.fasta.gz", optional: true),
        etc: files("results/*")
    )

    script:
    def args = getorganelle_fromreads_args ?: ''
    prefix = output_prefix ?: id

    """
    get_organelle_from_reads.py \\
        ${args} \\
        --prefix ${id}. \\
        -F ${organelle_type} \\
        --config-dir ${db} \\
        -t ${task.cpus} \\
        -1 ${fastq[0]} \\
        -2 ${fastq[1]} \\
        -o results

    if [ -f "\$(find results -name ${prefix}.${organelle_type}*graph1.1*fasta )" ]; then
        cp results/${prefix}.${organelle_type}*graph1.1*fasta results/${prefix}.${organelle_type}.fasta
        gzip results/${prefix}.${organelle_type}.fasta
    fi
    """

    stub:
    def args = getorganelle_fromreads_args ?: ''
    prefix = output_prefix ?: id
    """
    echo '${args}'
    mkdir results
    touch results/test_1.fastq
    touch results/test_2.fastq
    echo "" | gzip > results/${prefix}.${organelle_type}.fasta.gz
    """
}
