// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STADENIOLIB_SCRAMBLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path?,
        fai: Path?,
        gzi: Path?,
        stadeniolib_scramble_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cram: file("*.{cram,bam}"),
        gzi: file("*.gzi", optional: true),
    )

    script:
    def args = stadeniolib_scramble_args ?: ''
    def prefix = output_prefix ?: id

    def inputformat = reads.extension
    def outputformat = "cram"
    if ("-O sam" in args) {
        outputformat = "sam"
    }
    else if ("-O bam" in args) {
        outputformat = "bam"
    }

    def reference = (fasta && fai) ? "-r ${fasta}" : ''
    if (outputformat == "cram" && !reference) {
        error("Cannot convert to CRAM without a reference")
    }

    def gz_index = gzi ? "-g ${gzi}" : ''

    if ((outputformat == "cram" || outputformat == "sam") && gz_index) {
        gz_index = ''
        error("Cannot use gzip index for CRAM or SAM output")
    }

    """
    scramble \
        ${args} \
        -I ${inputformat} \
        ${reference} \
        -t ${task.cpus} \
        ${reads} \
        ${prefix}.${outputformat}
    """

    stub:
    def args = stadeniolib_scramble_args ?: ''
    def prefix = output_prefix ?: id

    def outputformat = "cram"
    if ("-O sam" in args) {
        outputformat = "sam"
    }
    else if ("-O bam" in args) {
        outputformat = "bam"
    }

    def reference = (fasta && fai) ? "-r ${fasta}" : ''
    if (outputformat == "cram" && !reference) {
        error("Cannot convert to CRAM without a reference")
    }

    def gz_index = gzi ? "-g ${gzi}" : ''

    if ((outputformat == "cram" || outputformat == "sam") && gz_index) {
        gz_index = ''
        error("Cannot use gzip index for CRAM or SAM output")
    }

    """
    touch ${prefix}.${outputformat}
    """
}
