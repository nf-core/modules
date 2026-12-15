// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BBMAP_INDEX {
    tag id
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bbmap_index_args: String?
    )

    output:
    record(
        id: id,
        index: file('ref'),
    )

    script:
    def args = bbmap_index_args ?: ''
    """
    bbmap.sh \\
        ref="${fasta.name}" \\
        ${args} \\
        threads=${task.cpus} \\
        -Xmx${task.memory.toGiga()}g
    """

    stub:
    """
    mkdir -p ref/genome/1 ref/index/1
    echo "" | gzip > ref/genome/1/chr1.chrom.gz
    echo "" | gzip > ref/genome/1/scaffolds.txt.gz
    touch ref/genome/1/info.txt
    touch ref/genome/1/summary.txt
    touch ref/index/1/chr1_index_k13_c15_b1.block
    echo "" | gzip > ref/index/1/chr1_index_k13_c15_b1.block2.gz
    """
}
