// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HISAT2_BUILD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path?,
        splicesites: Path?,
        hisat2_memory_input: String?,
        hisat2_build_args: String?
    )

    output:
    record(
        id: id,
        index: file("hisat2", type: 'dir'),
    )

    script:
    def args = hisat2_build_args ?: ''

    if (!task.memory) {
        error("[HISAT2 index build] No memory specified for process. Please configure memory for 'process_high' label.")
    }
    def avail_mem = task.memory.toGiga()
    def hisat2_build_memory = hisat2_memory_input ? (hisat2_memory_input as MemoryUnit).toGiga() : 2147483647

    def ss = ''
    def exon = ''
    def extract_exons = ''

    if (avail_mem >= hisat2_build_memory) {
        log.info("[HISAT2 index build] ${avail_mem} GB available, using splice sites and exons to build HISAT2 index")
        extract_exons = gtf ? "hisat2_extract_exons.py ${gtf} > ${gtf.baseName}.exons.txt" : ""
        ss = splicesites ? "--ss ${splicesites}" : ""
        exon = gtf ? "--exon ${gtf.baseName}.exons.txt" : ""
    }
    else {
        log.info("[HISAT2 index build] Only ${avail_mem} GB available (< ${hisat2_build_memory} GB threshold), so NOT using splice sites and exons to build HISAT2 index.")
        log.info("[HISAT2 index build] Increase memory allocation or lower --hisat2_build_memory to enable splice-aware indexing.")
    }

    """
    mkdir hisat2
    ${extract_exons}
    hisat2-build \\
        -p ${task.cpus} \\
        ${ss} \\
        ${exon} \\
        ${args} \\
        ${fasta} \\
        hisat2/${fasta.baseName}
    """

    stub:
    """
    mkdir hisat2
    """
}
