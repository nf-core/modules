// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_FILTERCONSENSUSREADS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        index: Path,
        dict: Path,
        min_reads: String,
        min_baseq: Integer,
        max_base_error_rate: Float,
        fgbio_filterconsensusreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
    )

    script:
    def args = fgbio_filterconsensusreads_args ?: ''
    prefix = output_prefix ?: "${id}_consensus_filtered"
    def mem_gb = task.memory ? Math.max(1, task.memory.toGiga() - 1) : 8
    if (!task.memory) {
        log.info('[fgbio FilterConsensusReads] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fgbio \\
        -Xmx${mem_gb}g \\
        --tmp-dir=. \\
        --compression=0 \\
        FilterConsensusReads \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --ref ${fasta} \\
        --min-reads ${min_reads} \\
        --min-base-quality ${min_baseq} \\
        --max-base-error-rate ${max_base_error_rate} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_consensus_filtered"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    """
}
