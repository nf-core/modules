// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SALMON_INDEX {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        transcript_fasta: Path,
        genome_fasta: Path?,
        salmon_index_args: String?
    )

    output:
    record(
        id: id,
        index: file("salmon", type: 'dir'),
    )

    script:
    def args = salmon_index_args ?: ''
    def decoys = ''
    def fasta = "${transcript_fasta}"
    def genome = ''
    if (genome_fasta) {
        genome = "${genome_fasta}"
        if (genome.endsWith('.gz')) {
            genome = "<(gunzip -c ${genome_fasta})"
        }
        decoys = '-d decoys.txt'
        fasta = 'gentrome.fa'
    }
    def transcript = "${transcript_fasta}"
    if (transcript.endsWith('.gz')) {
        transcript = "<(gunzip -c ${transcript_fasta})"
    }
    """
    if [ -n '${genome}' ]; then
        grep '^>' ${genome} | cut -d ' ' -f 1 | cut -d \$'\\t' -f 1 | sed 's/>//g' > decoys.txt
        cat ${transcript} ${genome} > ${fasta}
    fi

    salmon \\
        index \\
        --threads ${task.cpus} \\
        -t ${fasta} \\
        ${decoys} \\
        ${args} \\
        -i salmon
    """

    stub:
    """
    mkdir salmon
    touch salmon/duplicate_clusters.tsv
    touch salmon/index.ctab
    touch salmon/index.ectab
    touch salmon/index.refinfo
    touch salmon/index.ssi
    touch salmon/index.ssi.mphf
    touch salmon/index.tct
    touch salmon/index.tdct
    touch salmon/info.json
    touch salmon/refseq.bin
    touch salmon/refseq_offsets.json
    """
}
