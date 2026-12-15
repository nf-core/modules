// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSCHECKMATE_FASTQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        snp_pt: Path,
        ngscheckmate_fastq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vaf: file("*.vaf"),
    )

    script:
    def args = ngscheckmate_fastq_args ?: ''
    def prefix = output_prefix ?: id
    def fastq2command = reads.size() == 2 ? " -2 ${reads[1]} " : ""

    """
    ngscheckmate_fastq -1 ${reads[0]} ${fastq2command} ${snp_pt} -p ${task.cpus} ${args} > ${prefix}.vaf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vaf
    """
}
