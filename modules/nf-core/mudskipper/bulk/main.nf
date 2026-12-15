// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MUDSKIPPER_BULK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        index: Path?,
        gtf: Path?,
        rad: Boolean,
        mudskipper_bulk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        rad: file("${prefix}.rad", optional: true),
    )

    script:
    def args = mudskipper_bulk_args ?: ''
    prefix = output_prefix ?: "${id}.transcriptome"
    def annot_param = ""
    if (index) {
        annot_param = "--index ${index}"
    }
    else {
        annot_param = "--gtf ${gtf}"
    }
    def suffix = rad ? "rad" : "bam"
    """
    export RUST_BACKTRACE=full
    mudskipper \\
        bulk \\
        ${annot_param} \\
        --alignment ${bam} \\
        --out ${prefix}.${suffix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.transcriptome"
    """
    touch ${prefix}.bam
    """
}
