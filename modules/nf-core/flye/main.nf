// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FLYE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        mode: String,
        flye_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta.gz"),
        gfa: file("*.gfa.gz"),
        gv: file("*.gv.gz"),
        txt: file("*.txt"),
        log: file("*.log"),
        json: file("*.json"),
    )

    script:
    def args = flye_args ?: ''
    def prefix = output_prefix ?: id
    def valid_mode = ["--pacbio-raw", "--pacbio-corr", "--pacbio-hifi", "--nano-raw", "--nano-corr", "--nano-hq"]
    if (!valid_mode.contains(mode)) {
        error("Unrecognised mode to run Flye. Options: ${valid_mode.join(', ')}")
    }
    """
    flye \\
        ${mode} \\
        ${reads.join(' ')} \\
        --out-dir . \\
        --threads \\
        ${task.cpus} \\
        ${args}

    gzip -c assembly.fasta > ${prefix}.assembly.fasta.gz
    gzip -c assembly_graph.gfa > ${prefix}.assembly_graph.gfa.gz
    gzip -c assembly_graph.gv > ${prefix}.assembly_graph.gv.gz
    mv assembly_info.txt ${prefix}.assembly_info.txt
    mv flye.log ${prefix}.flye.log
    mv params.json ${prefix}.params.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo stub | gzip -c > ${prefix}.assembly.fasta.gz
    echo stub | gzip -c > ${prefix}.assembly_graph.gfa.gz
    echo stub | gzip -c > ${prefix}.assembly_graph.gv.gz
    echo contig_1 > ${prefix}.assembly_info.txt
    echo stub > ${prefix}.flye.log
    echo stub > ${prefix}.params.json
    """
}
